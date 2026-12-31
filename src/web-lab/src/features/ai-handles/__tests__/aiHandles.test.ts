import { act, createElement } from 'react';
import { createRoot, type Root } from 'react-dom/client';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import {
  createDefaultScenario,
  type FieldKey,
  type FrameEvent,
  type MooringProbeSpec,
  type ScalarTelemetry,
  type ScenarioConfig,
  type ShelAiEvent,
  type SpotlightDirective,
} from '../../../contracts';
import { evaluateBathymetry } from '../../builder/fieldSynthesis';
import { parseScenarioJson } from '../../builder/serialization';
import { TelemetryHistoryBuffer } from '../../telemetry/telemetryStore';
import {
  DOM_HANDLES,
  DOM_HANDLE_IDS,
  SHEL_RPC_REPLY_SOURCE,
  SHEL_RPC_REQUEST_SOURCE,
  SpotlightOverlay,
  TELEMETRY_CSV_COLUMNS,
  buildFieldCsv,
  buildScenarioJson,
  buildSnapshotJson,
  buildTelemetryCsv,
  createShelLabBridge,
  escapeCsvCell,
  getOwningTabForDomHandle,
  listPresentDomHandles,
  mountWindowBridge,
  queryDomHandle,
  sculptBathymetryOps,
  type LabControlAdapter,
  type StencilOpenRequest,
  type TelemetryViewState,
} from '../index';

function makeSyntheticFrame(
  scenario: ScenarioConfig,
  step: number,
  opts?: { unstable?: boolean; etaPeak?: number },
): FrameEvent {
  const { nx, ny } = scenario.grid;
  const nt = nx * ny;
  const depth = evaluateBathymetry(scenario);
  const eta = new Float32Array(nt);
  const speed = new Float32Array(nt);
  const wetMask = new Float32Array(nt);
  const etaPeak = opts?.etaPeak ?? 0.42;

  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const idx = j * nx + i;
      const wet = depth[idx] > 0;
      wetMask[idx] = wet ? 1 : 0;
      if (wet) {
        // Peak at (ix=2, iy=1), minimum at (ix=0, iy=0)
        const val =
          i === 2 && j === 1
            ? etaPeak
            : i === 0 && j === 0
              ? -0.15
              : 0.05 * Math.sin(i * 0.4 + j * 0.2);
        eta[idx] = val;
        speed[idx] = Math.abs(val) * 0.5;
      }
    }
  }

  const time = step * scenario.time.dt;
  const telemetry: ScalarTelemetry = {
    step,
    time,
    volume: 1000 + step * 0.5,
    totalVolume: 500000 + step * 0.5,
    kineticEnergy: 120 + step * 2,
    potentialEnergy: 880 - step * 1.5,
    totalEnergy: 1000 + step * 0.5,
    enstrophy: 1.25e-6,
    sqStrain: 0.8e-6,
    okuboWeiss: -0.45e-6,
    momentumU: 12.4,
    momentumV: -3.1,
    maxEta: etaPeak,
    minEta: -0.15,
    maxSpeed: etaPeak * 0.5,
    cfl: 0.18,
    wetCellFraction: 0.95,
    tracerMass: 42.5,
  };

  return {
    type: 'FRAME',
    step,
    time,
    cfl: telemetry.cfl,
    unstable: opts?.unstable ?? false,
    telemetry,
    fields: {
      eta,
      d: depth,
      speed,
      wet_mask: wetMask,
    },
    probeSamples: {},
    stepMs: 1.2,
  };
}

interface MockHarness {
  adapter: LabControlAdapter;
  state: {
    activeTab: string;
    simState: 'idle' | 'running' | 'paused' | 'unstable' | 'error';
    scenario: ScenarioConfig;
    latestFrame: FrameEvent | null;
    history: TelemetryHistoryBuffer;
    probes: MooringProbeSpec[];
    view: TelemetryViewState;
    spotlight: SpotlightDirective | null;
    lastLexiconId: string | null;
    lastStencil: StencilOpenRequest | null;
    downloads: Array<{ filename: string; content: string; mimeType: string }>;
    unstableAtStep: number | null;
  };
}

function createMockHarness(initialScenario?: ScenarioConfig): MockHarness {
  const scenario = initialScenario ?? {
    ...createDefaultScenario(),
    grid: { nx: 16, ny: 12, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
  };
  const history = new TelemetryHistoryBuffer(500);
  const frame0 = makeSyntheticFrame(scenario, 0);
  history.push(frame0);

  const state: MockHarness['state'] = {
    activeTab: 'builder',
    simState: 'paused',
    scenario,
    latestFrame: frame0,
    history,
    probes: [],
    view: {
      map2dField: 'eta',
      map3dField: 'eta',
      colormap2d: 'RdBu',
      colormap3d: 'RdBu',
      showQuivers: false,
      showStreamlines: false,
      showBathyContours: true,
      show3D: true,
    },
    spotlight: null,
    lastLexiconId: null,
    lastStencil: null,
    downloads: [],
    unstableAtStep: null,
  };

  const adapter: LabControlAdapter = {
    getActiveTab: () => state.activeTab,
    getEngineBackend: () => 'wasm',
    getSimState: () => state.simState,
    getScenario: () => state.scenario,
    getLatestFrame: () => state.latestFrame,
    getTelemetryHistory: () => state.history,
    getProbes: () => [...state.probes],
    getViewState: () => ({ ...state.view }),
    getBaseUrl: () => 'https://shel.example.org/lab/',

    navigate: (tab) => {
      state.activeTab = tab;
    },
    setSpotlight: (directive) => {
      state.spotlight = directive;
    },
    openLexicon: (entryId) => {
      state.lastLexiconId = entryId;
    },
    openStencil: (req) => {
      state.lastStencil = req;
      state.activeTab = 'stencil';
    },

    setScenario: (next) => {
      state.scenario = next;
    },

    simInit: (sc) => {
      if (sc) state.scenario = sc;
      state.history.reset();
      const f = makeSyntheticFrame(state.scenario, 0);
      state.latestFrame = f;
      state.history.push(f);
      state.simState = 'paused';
    },
    simPlay: () => {
      state.simState = 'running';
    },
    simPause: () => {
      state.simState = 'paused';
    },
    simStep: (count) => {
      const nextStep = (state.latestFrame?.step ?? 0) + count;
      const isUnstable =
        state.unstableAtStep !== null && nextStep >= state.unstableAtStep;
      const frame = makeSyntheticFrame(state.scenario, nextStep, {
        unstable: isUnstable,
      });
      state.latestFrame = frame;
      state.history.push(frame);
      if (isUnstable) state.simState = 'unstable';
      return frame;
    },
    simReset: () => {
      state.history.reset();
      const f = makeSyntheticFrame(state.scenario, 0);
      state.latestFrame = f;
      state.history.push(f);
      state.simState = 'idle';
    },

    addProbe: (probe) => {
      state.probes.push(probe);
    },
    removeProbe: (probeId) => {
      const idx = state.probes.findIndex((p) => p.id === probeId);
      if (idx === -1) return false;
      state.probes.splice(idx, 1);
      return true;
    },
    setViewState: (patch) => {
      state.view = { ...state.view, ...patch };
      return { ...state.view };
    },
    downloadFile: (filename, content, mimeType) => {
      state.downloads.push({ filename, content, mimeType });
      return true;
    },
  };

  return { adapter, state };
}

describe('domHandles catalog & DOM helpers', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  it('exports canonical handles across nav, builder, telemetry, stencil, and lexicon', () => {
    expect(DOM_HANDLE_IDS.length).toBeGreaterThanOrEqual(30);
    expect(DOM_HANDLES['builder.cfl-banner'].tab).toBe('builder');
    expect(DOM_HANDLES['telemetry.map2d'].tab).toBe('telemetry');
    expect(DOM_HANDLES['stencil.canvas'].tab).toBe('stencil');
    expect(DOM_HANDLES['lexicon.search'].tab).toBe('lexicon');
    expect(DOM_HANDLES['nav.ai-assistant'].tab).toBeNull();
    expect(getOwningTabForDomHandle('builder.cfl-banner')).toBe('builder');
    expect(getOwningTabForDomHandle('telemetry.custom-drawer')).toBe('telemetry');
    expect(getOwningTabForDomHandle('nav.share')).toBeNull();
  });

  it('queries mounted [data-shel-handle] elements and lists present handles in DOM order', () => {
    document.body.innerHTML = `
      <div data-shel-handle="nav.tab.builder"></div>
      <section data-shel-handle="builder.cfl-banner"></section>
      <div data-shel-handle="nav.tab.builder"></div>
    `;

    const el = queryDomHandle('builder.cfl-banner');
    expect(el).not.toBeNull();
    expect(el?.tagName).toBe('SECTION');
    expect(queryDomHandle('does.not.exist')).toBeNull();
    expect(listPresentDomHandles()).toEqual(['nav.tab.builder', 'builder.cfl-banner']);
  });
});

describe('bathymetrySculpt programmatic sculptor', () => {
  it('sculpts flatten, seamount, trench, sloping_beach, island_circle, land_rect, and channel_strait with exact ny*nx length', () => {
    const base: ScenarioConfig = {
      ...createDefaultScenario(),
      grid: { nx: 20, ny: 16, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
    };
    const nt = base.grid.nx * base.grid.ny;

    // 1. Flatten + seamount + trench
    const r1 = sculptBathymetryOps(base, [
      { op: 'flatten', depth: 100 },
      { op: 'seamount', xFrac: 0.5, yFrac: 0.5, amplitude: 60, sigmaCells: 2 },
      { op: 'trench', xFrac: 0.2, yFrac: 0.5, depthDelta: 50, sigmaCells: 2 },
    ]);
    expect(r1.depth).toHaveLength(nt);
    expect(r1.scenario.bathymetry.preset).toBe('custom');
    expect(r1.scenario.bathymetry.customDepth).toHaveLength(nt);
    expect(r1.opsApplied).toBe(3);
    // Center seamount is strictly shallower than 100m
    const centerIdx = 8 * 20 + 10;
    expect(r1.depth[centerIdx]).toBeLessThan(65);
    // Trench on west side is strictly deeper than 100m
    const trenchIdx = 8 * 20 + 4;
    expect(r1.depth[trenchIdx]).toBeGreaterThan(125);

    // 2. Sloping beach (west deep -> east dry upland)
    const r2 = sculptBathymetryOps(base, [
      { op: 'sloping_beach', deepDepth: 20, shallowDepth: -4, direction: 'west_to_east' },
    ]);
    expect(r2.depth).toHaveLength(nt);
    expect(r2.depth[0]).toBeCloseTo(20, 5);
    expect(r2.depth[19]).toBeCloseTo(-4, 5);
    expect(r2.stats.dryCells).toBeGreaterThan(0);
    expect(r2.stats.wetCells).toBeGreaterThan(0);

    // 3. Island circle + land rect + channel strait carving water back through land
    const r3 = sculptBathymetryOps(base, [
      { op: 'flatten', depth: 60 },
      { op: 'island_circle', xFrac: 0.5, yFrac: 0.5, radiusCells: 2.5 },
      { op: 'land_rect', xMinFrac: 0.8, xMaxFrac: 1.0, yMinFrac: 0, yMaxFrac: 1.0 },
      { op: 'channel_strait', orientation: 'zonal', centerFrac: 0.5, widthFrac: 0.25, channelDepth: 35 },
    ]);
    expect(r3.depth).toHaveLength(nt);
    // Channel carved straight through the eastern land_rect at j=8, i=18
    expect(r3.depth[8 * 20 + 18]).toBeCloseTo(35, 5);
    // Eastern land outside the channel remains dry land (j=0, i=18)
    expect(r3.depth[0 * 20 + 18]).toBeLessThanOrEqual(0);
    expect(r3.depth.every((v) => Number.isFinite(v))).toBe(true);
  });
});

describe('exporters (JSON & RFC-4180 CSV)', () => {
  it('escapes RFC-4180 CSV cells correctly', () => {
    expect(escapeCsvCell('plain')).toBe('plain');
    expect(escapeCsvCell('hello, world')).toBe('"hello, world"');
    expect(escapeCsvCell('say "hi"')).toBe('"say ""hi"""');
    expect(escapeCsvCell('line1\nline2')).toBe('"line1\nline2"');
    expect(escapeCsvCell(null)).toBe('');
    expect(escapeCsvCell(Number.NaN)).toBe('');
  });

  it('builds valid ScenarioConfig JSON that round-trips via parseScenarioJson', () => {
    const sc = createDefaultScenario();
    const json = buildScenarioJson(sc);
    const parsed = parseScenarioJson(json);
    expect(parsed.ok).toBe(true);
    if (parsed.ok) {
      expect(parsed.scenario.id).toBe(sc.id);
      expect(parsed.scenario.grid.nx).toBe(sc.grid.nx);
    }
  });

  it('builds valid RFC-4180 telemetry CSV with 13 canonical columns and accurate values', () => {
    const sc = createDefaultScenario();
    const history = new TelemetryHistoryBuffer(100);
    history.push(makeSyntheticFrame(sc, 0));
    history.push(makeSyntheticFrame(sc, 10));

    const csv = buildTelemetryCsv(history);
    const lines = csv.split('\n');
    expect(lines).toHaveLength(3);
    expect(lines[0]).toBe(TELEMETRY_CSV_COLUMNS.join(','));

    const row1 = lines[2].split(',');
    expect(row1).toHaveLength(TELEMETRY_CSV_COLUMNS.length);
    expect(Number(row1[0])).toBe(10); // step
    expect(Number(row1[1])).toBe(10 * sc.time.dt); // time_s
    expect(Number(row1[2])).toBeCloseTo(1005, 5); // TE_J
    expect(Number(row1[11])).toBeCloseTo(0.95, 5); // wet_fraction
    expect(Number(row1[12])).toBeCloseTo(42.5, 5); // tracer_mass
  });

  it('builds valid 2D field CSV with metadata comment header and ny x nx rows', () => {
    const data = new Float32Array([1.5, 2.25, 3.0, 4.5, 5.0, 6.75]);
    const csv = buildFieldCsv({
      fieldKey: 'eta',
      data,
      nx: 3,
      ny: 2,
      dx: 1000,
      dy: 500,
      step: 42,
      timeSec: 84,
    });
    const lines = csv.split('\n');
    expect(lines[0]).toBe('# field=eta, step=42, time_s=84, dx=1000, dy=500, nx=3, ny=2');
    expect(lines).toHaveLength(3);
    expect(lines[1].split(',').map(Number)).toEqual([1.5, 2.25, 3]);
    expect(lines[2].split(',').map(Number)).toEqual([4.5, 5, 6.75]);
  });

  it('builds bundled snapshot JSON with selected fields only', () => {
    const sc = createDefaultScenario();
    const frame = makeSyntheticFrame(sc, 5);
    const raw = buildSnapshotJson({
      scenario: sc,
      step: 5,
      timeSec: 10,
      telemetry: frame.telemetry,
      fields: frame.fields,
      selectedFields: ['eta'],
    });
    const parsed = JSON.parse(raw) as {
      schemaVersion: string;
      step: number;
      fields: Record<string, number[]>;
    };
    expect(parsed.schemaVersion).toBe('shel-snapshot/v1');
    expect(parsed.step).toBe(5);
    expect(Object.keys(parsed.fields)).toEqual(['eta']);
    expect(parsed.fields.eta).toHaveLength(sc.grid.nx * sc.grid.ny);
  });
});

describe('ShelLabAiBridge (`createShelLabBridge`)', () => {
  it('lab.describe returns valid shel-ai-handles/v1 snapshot with all 30 core handles and JSON Schemas', async () => {
    const { adapter } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    expect(bridge.schemaVersion).toBe('shel-ai-handles/v1');
    const handles = bridge.listHandles();
    expect(handles.length).toBe(33);

    for (const h of handles) {
      expect(h.name).toMatch(/^(lab|scenario|sim|telemetry|data)\./);
      expect(h.parameters.type).toBe('object');
      expect(typeof h.description).toBe('string');
      expect(h.description.length).toBeGreaterThan(5);
    }

    const res = await bridge.invoke('lab.describe');
    expect(res.ok).toBe(true);
    const snap = bridge.describe();
    expect(snap.schemaVersion).toBe('shel-ai-handles/v1');
    expect(snap.activeTab).toBe('builder');
    expect(snap.engineBackend).toBe('wasm');
    expect(snap.stability.cfl).toBeGreaterThan(0);
    expect(snap.stability.cMaxMs).toBeGreaterThan(0);
    expect(snap.stability.suggestedSafeDt).toBeGreaterThan(0);
    expect(snap.telemetry?.step).toBe(0);
    expect(snap.availableHandles).toHaveLength(33);
  });

  it('enforces strict JSON Schema argument validation and rejects unknown handles', async () => {
    const { adapter } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    const unknown = await bridge.invoke('does.not.exist');
    expect(unknown.ok).toBe(false);
    expect(unknown.error).toContain('Unknown handle');

    const missingReq = await bridge.invoke('lab.navigate', {});
    expect(missingReq.ok).toBe(false);
    expect(missingReq.error).toContain('tab is required');

    const badEnum = await bridge.invoke('telemetry.getFieldStats', { fieldKey: 'not_a_field' });
    expect(badEnum.ok).toBe(false);
    expect(badEnum.error).toContain('must be one of');

    const badRange = await bridge.invoke('sim.step', { count: 0 });
    expect(badRange.ok).toBe(false);
    expect(badRange.error).toContain('>= 1');

    const badExtra = await bridge.invoke('lab.describe', { unexpectedProp: 123 });
    expect(badExtra.ok).toBe(false);
    expect(badExtra.error).toContain('not an allowed property');
  });

  it('supports navigation, auto-navigating spotlight highlights, lexicon, and stencil handles', async () => {
    const { adapter, state } = createMockHarness();
    const bridge = createShelLabBridge(adapter);
    const events: ShelAiEvent[] = [];
    bridge.subscribe((ev) => events.push(ev));

    const nav = await bridge.invoke('lab.navigate', { tab: 'telemetry' });
    expect(nav.ok).toBe(true);
    expect(state.activeTab).toBe('telemetry');

    // Highlighting a builder handle auto-navigates back to 'builder'
    const hl = await bridge.invoke('lab.highlightElement', {
      domHandle: 'builder.cfl-banner',
      title: 'Check CFL',
      message: 'Keep gravity-wave CFL below 0.5.',
    });
    expect(hl.ok).toBe(true);
    expect(state.activeTab).toBe('builder');
    expect(state.spotlight?.domHandle).toBe('builder.cfl-banner');
    expect(events.some((e) => e.type === 'SPOTLIGHT' && e.directive?.domHandle === 'builder.cfl-banner')).toBe(
      true,
    );

    const clear = await bridge.invoke('lab.clearHighlights');
    expect(clear.ok).toBe(true);
    expect(state.spotlight).toBeNull();

    const lex = await bridge.invoke('lab.openLexicon', { entryId: 'cfl-condition' });
    expect(lex.ok).toBe(true);
    expect(state.lastLexiconId).toBe('cfl-condition');

    const stencil = await bridge.invoke('lab.openStencil', {
      property: 'momentum_u',
      topology: 'open',
      boundaryMask: 2,
      openBcScheme: 'flather',
    });
    expect(stencil.ok).toBe(true);
    expect(state.lastStencil?.property).toBe('momentum_u');
    expect(state.activeTab).toBe('stencil');
  });

  it('scenario.patch detects unsafe CFL (dt=500s) and returns structured warnings + suggestedSafeDt', async () => {
    const { adapter, state } = createMockHarness(createDefaultScenario());
    const bridge = createShelLabBridge(adapter);

    const res = await bridge.invoke<{
      dt: number;
      stability: { cfl: number; suggestedSafeDt: number; status: string };
    }>('scenario.patch', {
      patch: { time: { dt: 500 } },
    });

    expect(res.ok).toBe(true);
    expect(state.scenario.time.dt).toBe(500);
    expect(res.data?.stability.status).toBe('danger');
    expect(res.data?.stability.cfl).toBeGreaterThan(5);
    expect(res.data?.stability.suggestedSafeDt).toBeGreaterThan(0);
    expect(res.data?.stability.suggestedSafeDt).toBeLessThan(50);
    expect(res.warnings && res.warnings.length).toBeGreaterThan(0);
    expect(res.spotlight?.domHandle).toBe('builder.cfl-banner');
  });

  it('handles scenario.listPresets, loadPreset, get, validate, sculptBathymetry, and setBoundary', async () => {
    const { adapter, state } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    const listed = await bridge.invoke<{ count: number; presets: Array<{ id: string; cfl: number }> }>(
      'scenario.listPresets',
    );
    expect(listed.ok).toBe(true);
    expect(listed.data?.count).toBeGreaterThanOrEqual(7);

    const loaded = await bridge.invoke('scenario.loadPreset', {
      presetId: 'coastal-sloping-beach',
      autoInit: true,
    });
    expect(loaded.ok).toBe(true);
    expect(state.scenario.id).toBe('coastal-sloping-beach');
    expect(state.scenario.wettingDrying.enabled).toBe(true);

    // Sculpt bathymetry via handle
    const sculpt = await bridge.invoke<{ length: number; opsApplied: number }>(
      'scenario.sculptBathymetry',
      {
        ops: [
          { op: 'flatten', depth: 40 },
          { op: 'seamount', amplitude: 25, sigmaCells: 3 },
          { op: 'island_circle', xFrac: 0.75, yFrac: 0.5, radiusCells: 2 },
        ],
      },
    );
    expect(sculpt.ok).toBe(true);
    expect(sculpt.data?.length).toBe(state.scenario.grid.nx * state.scenario.grid.ny);

    // scenario.get strips customDepth by default, includes when includeArrays: true
    const compact = await bridge.invoke<ScenarioConfig>('scenario.get');
    expect(compact.ok).toBe(true);
    expect(compact.data?.bathymetry.customDepth).toBeUndefined();
    const full = await bridge.invoke<ScenarioConfig>('scenario.get', { includeArrays: true });
    expect(full.data?.bathymetry.customDepth).toHaveLength(
      state.scenario.grid.nx * state.scenario.grid.ny,
    );

    // scenario.setBoundary updates Flather + tidal forcing + sponge cleanly
    const bcRes = await bridge.invoke('scenario.setBoundary', {
      side: 'west',
      kind: 'flather',
      tangentialRadiation: true,
      externalEta: { enabled: true, amplitude: 1.2, periodSec: 44714, phaseRad: 0.5 },
      sponge: { enabled: true, widthCells: 6, gamma: 0.08 },
    });
    expect(bcRes.ok).toBe(true);
    expect(state.scenario.boundaryConditions.sides.west.kind).toBe('flather');
    expect(state.scenario.boundaryConditions.sides.west.externalEta.amplitude).toBe(1.2);
    expect(state.scenario.boundaryConditions.sides.west.sponge.widthCells).toBe(6);

    // scenario.validate checks grid bounds, CFL, and Peclet number
    const validRes = await bridge.invoke<{ valid: boolean; pecletNumber: number | null }>(
      'scenario.validate',
    );
    expect(validRes.ok).toBe(true);
    expect(typeof validRes.data?.valid).toBe('boolean');
  });

  it('executes sim.init, play, pause, step, reset, and deterministic sim.runUntil (targetTime & unstable)', async () => {
    const { adapter, state } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    expect((await bridge.invoke('sim.init')).ok).toBe(true);
    expect((await bridge.invoke('sim.play', { stepsPerFrame: 4, targetFps: 30 })).ok).toBe(true);
    expect(state.simState).toBe('running');
    expect((await bridge.invoke('sim.pause')).ok).toBe(true);
    expect(state.simState).toBe('paused');

    const stepped = await bridge.invoke<{ step: number }>('sim.step', { count: 5 });
    expect(stepped.ok).toBe(true);
    expect(stepped.data?.step).toBe(5);

    const runTarget = await bridge.invoke<{
      finalStep: number;
      stoppedReason: string;
      delta: { deltaTotalEnergyRel: number; deltaVolume: number };
    }>('sim.runUntil', {
      maxSteps: 100,
      targetTimeSec: 25 * state.scenario.time.dt,
    });
    expect(runTarget.ok).toBe(true);
    expect(runTarget.data?.stoppedReason).toBe('target_time');
    expect(runTarget.data?.finalStep).toBe(25);
    expect(runTarget.data?.delta.deltaVolume).toBeGreaterThan(0);

    // Stop immediately on instability
    state.unstableAtStep = 30;
    const runUnstable = await bridge.invoke<{
      stoppedReason: string;
      unstable: boolean;
    }>('sim.runUntil', {
      maxSteps: 50,
      stopOnUnstable: true,
    });
    expect(runUnstable.ok).toBe(true);
    expect(runUnstable.data?.unstable).toBe(true);
    expect(runUnstable.data?.stoppedReason).toBe('unstable');
    expect(runUnstable.warnings?.length).toBeGreaterThan(0);

    expect((await bridge.invoke('sim.reset')).ok).toBe(true);
    expect(state.simState).toBe('idle');
  });

  it('handles telemetry summary, field stats, transect sampling, probes, view control, and all data exporters', async () => {
    const { adapter, state } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    await bridge.invoke('sim.step', { count: 4 });

    const summary = await bridge.invoke<{ historyPoints: number }>('telemetry.getSummary');
    expect(summary.ok).toBe(true);
    expect(summary.data?.historyPoints).toBe(2);

    const stats = await bridge.invoke<{
      min: number;
      max: number;
      maxLoc: { ix: number; iy: number };
      minLoc: { ix: number; iy: number };
      wetCellCount: number;
    }>('telemetry.getFieldStats', { fieldKey: 'eta' });
    expect(stats.ok).toBe(true);
    expect(stats.data?.max).toBeCloseTo(0.42, 4);
    expect(stats.data?.maxLoc).toEqual({ ix: 2, iy: 1 });
    expect(stats.data?.min).toBeCloseTo(-0.15, 4);
    expect(stats.data?.minLoc).toEqual({ ix: 0, iy: 0 });
    expect(stats.data?.wetCellCount).toBe(state.scenario.grid.nx * state.scenario.grid.ny);

    const transect = await bridge.invoke<{
      coordM: number[];
      eta: number[];
      depth: number[];
      speed: number[];
    }>('telemetry.sampleTransect', { axis: 'x', index: 1 });
    expect(transect.ok).toBe(true);
    expect(transect.data?.coordM).toHaveLength(state.scenario.grid.nx);
    expect(transect.data?.eta[2]).toBeCloseTo(0.42, 4);

    const added = await bridge.invoke<{ probe: MooringProbeSpec }>('telemetry.addProbe', {
      ix: 4,
      iy: 3,
      label: 'TideGauge-A',
    });
    expect(added.ok).toBe(true);
    expect(added.data?.probe.label).toBe('TideGauge-A');

    const removed = await bridge.invoke('telemetry.removeProbe', {
      probeId: added.data!.probe.id,
    });
    expect(removed.ok).toBe(true);

    const viewRes = await bridge.invoke<{ view: TelemetryViewState }>('telemetry.setView', {
      map2dField: 'speed',
      map3dField: 'eta',
      colormap2d: 'Turbo',
      showQuivers: true,
      show3D: false,
    });
    expect(viewRes.ok).toBe(true);
    expect(viewRes.data?.view.map2dField).toBe('speed');
    expect(viewRes.data?.view.colormap2d).toBe('Turbo');
    expect(viewRes.data?.view.show3D).toBe(false);

    // Exporters
    const scJson = await bridge.invoke<{ content: string; downloaded: boolean }>(
      'data.exportScenarioJson',
      { download: true },
    );
    expect(scJson.ok).toBe(true);
    expect(scJson.data?.downloaded).toBe(true);
    expect(state.downloads).toHaveLength(1);

    const shareUrl = await bridge.invoke<{ url: string; hash: string }>('data.exportShareUrl');
    expect(shareUrl.ok).toBe(true);
    expect(shareUrl.data?.hash.startsWith('#scenario=')).toBe(true);
    expect(shareUrl.data?.url).toContain('https://shel.example.org/lab/#scenario=');

    const telCsv = await bridge.invoke<{ content: string; rowCount: number }>(
      'data.exportTelemetryCsv',
    );
    expect(telCsv.ok).toBe(true);
    expect(telCsv.data?.rowCount).toBe(2);
    expect(telCsv.data?.content.split('\n')[0]).toBe(TELEMETRY_CSV_COLUMNS.join(','));

    const fieldCsv = await bridge.invoke<{ content: string; nx: number; ny: number }>(
      'data.exportFieldCsv',
      { fieldKey: 'eta' },
    );
    expect(fieldCsv.ok).toBe(true);
    const fieldLines = fieldCsv.data!.content.split('\n');
    expect(fieldLines[0]).toContain('# field=eta');
    expect(fieldLines).toHaveLength(1 + state.scenario.grid.ny);

    const snapJson = await bridge.invoke<{ content: string; includedFields: FieldKey[] }>(
      'data.exportSnapshotJson',
      { fields: ['eta', 'd'] },
    );
    expect(snapJson.ok).toBe(true);
    expect(snapJson.data?.includedFields).toEqual(['eta', 'd']);
  });

  it('dynamically registers & removes Wave 3/4 extension handles via registerHandle and LabExtensionRegistry', async () => {
    const { adapter } = createMockHarness();
    const extRegistry = createLabExtensionRegistry();
    const bridge = createShelLabBridge(adapter, { extensionRegistry: extRegistry });

    const baseCount = bridge.listHandles().length;

    // Direct bridge.registerHandle
    const unregisterDirect = bridge.registerHandle({
      name: 'twin.compareRuns',
      category: 'extension',
      description: 'Compare two twin simulation runs.',
      mutatesState: false,
      parameters: {
        type: 'object',
        required: ['runId'],
        properties: { runId: { type: 'string' } },
      },
      execute: (args) => ({ ok: true, data: { compared: args.runId } }),
    });

    expect(bridge.listHandles()).toHaveLength(baseCount + 1);
    const directRes = await bridge.invoke<{ compared: string }>('twin.compareRuns', { runId: 'run-42' });
    expect(directRes.ok).toBe(true);
    expect(directRes.data?.compared).toBe('run-42');

    unregisterDirect();
    expect(bridge.listHandles()).toHaveLength(baseCount);
    const afterRemove = await bridge.invoke('twin.compareRuns', { runId: 'run-42' });
    expect(afterRemove.ok).toBe(false);

    // Extension registry sync
    const unregisterExt = extRegistry.registerAiHandle({
      name: 'brain.ping',
      category: 'second_brain',
      description: 'Health check for Second Brain.',
      mutatesState: false,
      parameters: { type: 'object', properties: {} },
      execute: () => ({ ok: true, data: { pong: true } }),
    });
    expect(bridge.listHandles().some((h) => h.name === 'brain.ping')).toBe(true);
    expect((await bridge.invoke('brain.ping')).ok).toBe(true);

    unregisterExt();
    expect(bridge.listHandles().some((h) => h.name === 'brain.ping')).toBe(false);
  });
});

describe('windowBridge (`mountWindowBridge`)', () => {
  afterEach(() => {
    delete window.__SHEL_LAB__;
  });

  it('mounts window.__SHEL_LAB__, handles postMessage RPC, registers WebMCP tools, and cleans up', async () => {
    const { adapter } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    const registeredTools: string[] = [];
    const unregisteredTools: string[] = [];
    const origModelContext = Object.getOwnPropertyDescriptor(navigator, 'modelContext');
    Object.defineProperty(navigator, 'modelContext', {
      configurable: true,
      value: {
        registerTool: (tool: { name: string }) => {
          registeredTools.push(tool.name);
          return () => unregisteredTools.push(tool.name);
        },
      },
    });

    const unmount = mountWindowBridge(bridge);
    expect(window.__SHEL_LAB__).toBe(bridge);
    expect(registeredTools.length).toBe(bridge.listHandles().length);

    // Send postMessage RPC and verify reply
    const replyPromise = new Promise<{ source: string; id: string; result: { ok: boolean; data?: unknown } }>(
      (resolve) => {
        const onReply = (ev: MessageEvent) => {
          if (ev.data && ev.data.source === SHEL_RPC_REPLY_SOURCE && ev.data.id === 'rpc-1') {
            window.removeEventListener('message', onReply);
            resolve(ev.data);
          }
        };
        window.addEventListener('message', onReply);
      },
    );

    window.dispatchEvent(
      new MessageEvent('message', {
        source: window,
        origin: window.location.origin,
        data: {
          source: SHEL_RPC_REQUEST_SOURCE,
          id: 'rpc-1',
          handle: 'lab.describe',
          args: {},
        },
      }),
    );

    const reply = await replyPromise;
    expect(reply.source).toBe(SHEL_RPC_REPLY_SOURCE);
    expect(reply.result.ok).toBe(true);

    unmount();
    expect(window.__SHEL_LAB__).toBeUndefined();
    expect(unregisteredTools.length).toBe(registeredTools.length);

    if (origModelContext) {
      Object.defineProperty(navigator, 'modelContext', origModelContext);
    } else {
      delete (navigator as unknown as Record<string, unknown>).modelContext;
    }
  });
});

describe('SpotlightOverlay component', () => {
  let container: HTMLDivElement;
  let root: Root;

  beforeEach(() => {
    (globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }).IS_REACT_ACT_ENVIRONMENT = true;
    document.body.innerHTML = '';
    const target = document.createElement('div');
    target.setAttribute('data-shel-handle', 'builder.cfl-banner');
    target.getBoundingClientRect = () =>
      ({
        top: 120,
        left: 200,
        width: 280,
        height: 48,
        right: 480,
        bottom: 168,
        x: 200,
        y: 120,
        toJSON: () => ({}),
      }) as DOMRect;
    document.body.appendChild(target);

    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
  });

  afterEach(async () => {
    await act(async () => {
      root.unmount();
    });
    document.body.innerHTML = '';
  });

  it('renders focus ring + callout for a mounted [data-shel-handle] and dismisses on button click and Escape', async () => {
    const onDismiss = vi.fn();

    await act(async () => {
      root.render(
        createElement(SpotlightOverlay, {
          directive: {
            domHandle: 'builder.cfl-banner',
            title: 'CFL Stability Margin',
            message: 'Keep dt small enough so c_max * dt / dx <= 0.5.',
          },
          onDismiss,
        }),
      );
    });

    const overlay = container.querySelector('[data-testid="shel-spotlight-overlay"]');
    expect(overlay).not.toBeNull();
    expect(container.querySelector('[data-testid="shel-spotlight-ring"]')).not.toBeNull();
    expect(overlay?.textContent).toContain('CFL Stability Margin');
    expect(overlay?.textContent).toContain('builder.cfl-banner');

    // Click Dismiss button
    const dismissBtn = container.querySelector('[data-testid="shel-spotlight-dismiss"]') as HTMLButtonElement;
    expect(dismissBtn).not.toBeNull();
    await act(async () => {
      dismissBtn.click();
    });
    expect(onDismiss).toHaveBeenCalledTimes(1);

    // Press Escape key
    await act(async () => {
      window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape' }));
    });
    expect(onDismiss).toHaveBeenCalledTimes(2);
  });

  it('subscribes directly to bridge SPOTLIGHT events and clears on lab.clearHighlights', async () => {
    const { adapter } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    await act(async () => {
      root.render(createElement(SpotlightOverlay, { bridge }));
    });
    expect(container.querySelector('[data-testid="shel-spotlight-overlay"]')).toBeNull();

    await act(async () => {
      await bridge.invoke('lab.highlightElement', {
        domHandle: 'builder.cfl-banner',
        title: 'Watch CFL',
        message: 'Gravity wave speed controls the explicit timestep limit.',
      });
    });

    expect(container.querySelector('[data-testid="shel-spotlight-overlay"]')).not.toBeNull();
    expect(container.textContent).toContain('Watch CFL');

    await act(async () => {
      await bridge.invoke('lab.clearHighlights');
    });
    expect(container.querySelector('[data-testid="shel-spotlight-overlay"]')).toBeNull();
  });
});


describe('scenario.setRigidLid3d AI handle (v6.1.0)', () => {
  it('toggles 3D baroclinic rigid-lid mode ON/OFF and guards non-3D scenarios cleanly', async () => {
    const { adapter, state } = createMockHarness();
    const bridge = createShelLabBridge(adapter);

    // 1. Rejects 2D scenario when enableStage2IfNeeded is omitted/false
    const failRes = await bridge.invoke('scenario.setRigidLid3d', { enabled: true });
    expect(failRes.ok).toBe(false);

    // 2. Enables Stage 2 with rigid-lid ON (barotropicCoupling = false) when requested
    const onRes = await bridge.invoke<{ rigidLid: boolean; barotropicCoupling: boolean; mode: string }>(
      'scenario.setRigidLid3d',
      { enabled: true, enableStage2IfNeeded: true },
    );
    expect(onRes.ok).toBe(true);
    expect(onRes.data?.rigidLid).toBe(true);
    expect(onRes.data?.barotropicCoupling).toBe(false);
    expect(onRes.data?.mode).toBe('rigid_lid');
    expect(state.scenario.stage2?.enabled).toBe(true);
    expect(state.scenario.stage2?.barotropicCoupling).toBe(false);

    // 3. Toggles rigid-lid OFF -> coupled free-surface (barotropicCoupling = true)
    const offRes = await bridge.invoke<{ rigidLid: boolean; barotropicCoupling: boolean; mode: string }>(
      'scenario.setRigidLid3d',
      { enabled: false },
    );
    expect(offRes.ok).toBe(true);
    expect(offRes.data?.rigidLid).toBe(false);
    expect(offRes.data?.barotropicCoupling).toBe(true);
    expect(offRes.data?.mode).toBe('free_surface');
    expect(state.scenario.stage2?.barotropicCoupling).toBe(true);

    // 4. DOM handles are registered for SpotlightOverlay
    expect(DOM_HANDLE_IDS).toContain('builder.stage2-rigid-lid-on');
    expect(DOM_HANDLE_IDS).toContain('builder.stage2-rigid-lid-off');
  });
});
