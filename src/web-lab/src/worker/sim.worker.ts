/// <reference lib="webworker" />

/**
 * Dedicated ES-module Simulation Web Worker running the compiled Rust WASM
 * `ShelEngine` (`src/web-lab/src/wasm-pkg/`) over `WorkerProtocol v1`.
 *
 * Uses zero-copy `Transferable` `Float32Array` buffers packed via
 * `ShelEngine::pack_field_f32` so the UI main thread stays permanently free
 * for 60 FPS WebGL2 / Three.js / uPlot rendering.
 */

import initWasm, { ShelEngine, type InitOutput } from '../wasm-pkg/shel_wasm_engine.js';
import {
  FIELD_ID_MAP,
  HYDRO3D_PROP_ID_MAP,
  PLANETARY_FIELD_ID_MAP,
  type BaroclinicEnergyTelemetry,
  type DrifterSnapshot,
  type ExportedSnapshot,
  type FieldKey,
  type FrameEvent,
  type Hydro3DPropertyKey,
  type Hydro3DTelemetrySummary,
  type Hydro3DVolumeSnapshot,
  type MooringProbeSpec,
  type Planetary3DTelemetrySummary,
  type PlanetaryFieldKey,
  type PlanetaryFieldSnapshot,
  type PlanetaryTelemetrySummary,
  type ProbeSample,
  type ReadyEvent,
  type ScalarTelemetry,
  type ScenarioConfig,
  type SnapshotEvent,
  type StatusEvent,
  type WorkerCommand,
  type WorkerEvent,
} from '../contracts';

const ctx: DedicatedWorkerGlobalScope = self as unknown as DedicatedWorkerGlobalScope;

let wasmExports: InitOutput | null = null;
let wasmInitPromise: Promise<InitOutput> | null = null;
let engine: ShelEngine | null = null;
let currentScenario: ScenarioConfig | null = null;

let activeFields: FieldKey[] = ['eta', 'u_t', 'v_t', 'speed', 'tracer', 'wet_mask'];
let hydro3dVolumeProps: Hydro3DPropertyKey[] = ['temp', 'rho_prime', 'speed', 'vorticity'];
let probes: MooringProbeSpec[] = [];
let running = false;
let isUnstable = false;
let stepsPerFrame = 2;
let targetFps = 60;
let loopTimer: ReturnType<typeof setTimeout> | null = null;

const DEFAULT_TELEMETRY: ScalarTelemetry = {
  step: 0,
  time: 0,
  volume: 0,
  totalVolume: 0,
  kineticEnergy: 0,
  potentialEnergy: 0,
  totalEnergy: 0,
  enstrophy: 0,
  sqStrain: 0,
  okuboWeiss: 0,
  momentumU: 0,
  momentumV: 0,
  maxEta: 0,
  minEta: 0,
  maxSpeed: 0,
  cfl: 0,
  wetCellFraction: 1,
  tracerMass: 0,
};

function postEvent(event: WorkerEvent, transfer?: Transferable[]): void {
  if (transfer && transfer.length > 0) {
    ctx.postMessage(event, transfer);
  } else {
    ctx.postMessage(event);
  }
}

function postStatus(state: StatusEvent['state'], message?: string): void {
  postEvent({ type: 'STATUS', state, message });
}

async function ensureWasmReady(): Promise<InitOutput> {
  if (wasmExports) return wasmExports;
  if (!wasmInitPromise) {
    const wasmUrl = new URL('../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    wasmInitPromise = initWasm({ module_or_path: wasmUrl })
      .then((exports) => {
        wasmExports = exports;
        return exports;
      })
      .catch((err) => {
        wasmInitPromise = null;
        throw err;
      });
  }
  return wasmInitPromise;
}

function stopLoop(): void {
  running = false;
  if (loopTimer !== null) {
    clearTimeout(loopTimer);
    loopTimer = null;
  }
}

function sanitizeTelemetry(rawJson: string): { telemetry: ScalarTelemetry; hasNonFinite: boolean } {
  let parsed: Record<string, unknown> = {};
  try {
    parsed = JSON.parse(rawJson) as Record<string, unknown>;
  } catch {
    return { telemetry: { ...DEFAULT_TELEMETRY }, hasNonFinite: true };
  }

  let hasNonFinite = false;
  const readNum = (key: keyof ScalarTelemetry, fallback = 0): number => {
    const val = parsed[key];
    if (typeof val !== 'number' || !Number.isFinite(val)) {
      hasNonFinite = true;
      return fallback;
    }
    return val;
  };

  const telemetry: ScalarTelemetry = {
    step: readNum('step', 0),
    time: readNum('time', 0),
    volume: readNum('volume', 0),
    totalVolume: readNum('totalVolume', 0),
    kineticEnergy: readNum('kineticEnergy', 0),
    potentialEnergy: readNum('potentialEnergy', 0),
    totalEnergy: readNum('totalEnergy', 0),
    enstrophy: readNum('enstrophy', 0),
    sqStrain: readNum('sqStrain', 0),
    okuboWeiss: readNum('okuboWeiss', 0),
    momentumU: readNum('momentumU', 0),
    momentumV: readNum('momentumV', 0),
    maxEta: readNum('maxEta', 0),
    minEta: readNum('minEta', 0),
    maxSpeed: readNum('maxSpeed', 0),
    cfl: readNum('cfl', 0),
    wetCellFraction: readNum('wetCellFraction', 0),
    tracerMass: readNum('tracerMass', 0),
  };

  if (Math.abs(telemetry.maxEta) > 1e6 || Math.abs(telemetry.minEta) > 1e6 || telemetry.maxSpeed > 1e5) {
    hasNonFinite = true;
  }

  return { telemetry, hasNonFinite };
}

function sanitizeProbeSample(rawJson: string, fallbackTime: number): ProbeSample {
  try {
    const p = JSON.parse(rawJson) as Record<string, unknown>;
    const num = (k: string, fb = 0) =>
      typeof p[k] === 'number' && Number.isFinite(p[k] as number) ? (p[k] as number) : fb;
    return {
      time: num('time', fallbackTime),
      eta: num('eta', 0),
      h: num('h', 0),
      u: num('u', 0),
      v: num('v', 0),
      speed: num('speed', 0),
      pv: num('pv', 0),
      tracer: num('tracer', 0),
      wet: Boolean(p.wet),
    };
  } catch {
    return {
      time: fallbackTime,
      eta: 0,
      h: 0,
      u: 0,
      v: 0,
      speed: 0,
      pv: 0,
      tracer: 0,
      wet: false,
    };
  }
}

/**
 * Copy a packed `f32` visualization field out of WASM linear memory into a
 * standalone `Float32Array` ready for zero-copy `Transferable` postMessage.
 */
function extractFieldF32(eng: ShelEngine, exports: InitOutput, key: FieldKey): Float32Array {
  const fieldId = FIELD_ID_MAP[key];
  const ptr = eng.pack_field_f32(fieldId);
  const len = eng.field_f32_len();
  // Always read `exports.memory.buffer` fresh in case WASM memory grew.
  const wasmView = new Float32Array(exports.memory.buffer, ptr, len);
  const out = new Float32Array(len);
  out.set(wasmView);
  return out;
}

function extractHydro3DVolumeF32(
  eng: ShelEngine,
  exports: InitOutput,
  propKey: Hydro3DPropertyKey,
): Float32Array | null {
  if (typeof eng.pack_hydro3d_volume_f32 !== 'function') return null;
  const propId = HYDRO3D_PROP_ID_MAP[propKey];
  const ptr = eng.pack_hydro3d_volume_f32(propId);
  const len = eng.hydro3d_volume_f32_len();
  if (len === 0) return null;
  const wasmView = new Float32Array(exports.memory.buffer, ptr, len);
  const out = new Float32Array(len);
  out.set(wasmView);
  return out;
}

function extractPlanetaryFieldF32(
  eng: ShelEngine,
  exports: InitOutput,
  key: PlanetaryFieldKey,
): Float32Array | null {
  if (typeof eng.pack_planetary_field_f32 !== 'function') return null;
  const fieldId = PLANETARY_FIELD_ID_MAP[key];
  const ptr = eng.pack_planetary_field_f32(fieldId);
  const len = eng.planetary_field_f32_len();
  if (len === 0) return null;
  const wasmView = new Float32Array(exports.memory.buffer, ptr, len);
  const out = new Float32Array(len);
  out.set(wasmView);
  return out;
}

function extractStaticMask(eng: ShelEngine, exports: InitOutput): Uint8Array {
  const nt = eng.nx() * eng.ny();
  const ptr = eng.mask_t_ptr();
  const wasmView = new Uint8Array(exports.memory.buffer, ptr, nt);
  const out = new Uint8Array(nt);
  out.set(wasmView);
  return out;
}

function sampleAllProbes(eng: ShelEngine, simTime: number): Record<string, ProbeSample> {
  const out: Record<string, ProbeSample> = {};
  if (probes.length === 0) return out;
  const nx = eng.nx();
  const ny = eng.ny();
  for (const probe of probes) {
    const ix = Math.max(0, Math.min(nx - 1, Math.round(probe.ix)));
    const iy = Math.max(0, Math.min(ny - 1, Math.round(probe.iy)));
    out[probe.id] = sanitizeProbeSample(eng.sample_probe_json(iy, ix), simTime);
  }
  return out;
}

function emitCurrentFrame(stepMs: number, stepOk: boolean): boolean {
  if (!engine || !wasmExports || !currentScenario) return false;

  engine.compute_diagnostics();
  const { telemetry, hasNonFinite } = sanitizeTelemetry(engine.telemetry_json());
  const unstable = !stepOk || hasNonFinite;

  const fields: Partial<Record<FieldKey, Float32Array>> = {};
  const transfer: Transferable[] = [];
  const seen = new Set<FieldKey>();
  for (const key of activeFields) {
    if (seen.has(key)) continue;
    seen.add(key);
    const buf = extractFieldF32(engine, wasmExports, key);
    fields[key] = buf;
    transfer.push(buf.buffer);
  }

  const probeSamples = sampleAllProbes(engine, telemetry.time);

  // Wave 4 B3: Attach Lagrangian RK4 drifter snapshot when active
  let drifters: DrifterSnapshot | undefined;
  if (typeof engine.drifter_count === 'function' && engine.drifter_count() > 0) {
    try {
      const raw = JSON.parse(engine.drifter_snapshot_json()) as {
        count?: number;
        xMeters?: number[];
        yMeters?: number[];
        okuboWeiss?: number[];
        alive?: number[];
      };
      const count = typeof raw.count === 'number' ? raw.count : 0;
      if (count > 0 && Array.isArray(raw.xMeters) && Array.isArray(raw.yMeters)) {
        const positions = new Float32Array(count * 2);
        for (let k = 0; k < count; k += 1) {
          positions[k * 2] = raw.xMeters[k] ?? 0;
          positions[k * 2 + 1] = raw.yMeters[k] ?? 0;
        }
        const okuboWeiss = new Float32Array(raw.okuboWeiss ?? new Array(count).fill(0));
        const alive = new Uint8Array(raw.alive ?? new Array(count).fill(1));
        drifters = { count, positions, okuboWeiss, alive };
        transfer.push(positions.buffer, okuboWeiss.buffer, alive.buffer);
      }
    } catch {
      // Ignore malformed drifter snapshot
    }
  }

  // Wave 4 B4: Attach two-layer baroclinic energy & internal Rossby radius telemetry when enabled
  let baroclinicEnergy: BaroclinicEnergyTelemetry | undefined;
  if (
    currentScenario.twoLayer?.enabled &&
    typeof engine.baroclinic_telemetry_json === 'function'
  ) {
    try {
      const raw = JSON.parse(engine.baroclinic_telemetry_json()) as Record<string, unknown> | null;
      if (raw && typeof raw === 'object') {
        const num = (k: string, alt?: string) => {
          const v = raw[k] ?? (alt ? raw[alt] : undefined);
          return typeof v === 'number' && Number.isFinite(v) ? v : 0;
        };
        baroclinicEnergy = {
          apeInternal: num('apeInternal'),
          ke1: num('ke1', 'keLayer1'),
          ke2: num('ke2', 'keLayer2'),
          rdInternal: num('rdInternal', 'baroclinicRdM'),
          // Preserve extended camelCase keys for B4 drawer readouts
          ...(raw as Partial<BaroclinicEnergyTelemetry>),
        };
      }
    } catch {
      // Ignore malformed baroclinic telemetry
    }
  }

  // Wave 8 v3.1: Attach full 3D hydrostatic/baroclinic volume arrays when Stage 2 is enabled
  let hydro3dVolume: Hydro3DVolumeSnapshot | undefined;
  if (
    currentScenario.stage2?.enabled &&
    typeof engine.hydro3d_nz === 'function' &&
    engine.hydro3d_nz() > 0
  ) {
    const nz = engine.hydro3d_nz();
    const uVol = extractHydro3DVolumeF32(engine, wasmExports, 'u');
    const vVol = extractHydro3DVolumeF32(engine, wasmExports, 'v');
    const wVol = extractHydro3DVolumeF32(engine, wasmExports, 'w');
    if (uVol && vVol && wVol) {
      transfer.push(uVol.buffer, vVol.buffer, wVol.buffer);
      const scalars: Partial<Record<Hydro3DPropertyKey, Float32Array>> = {
        u: uVol,
        v: vVol,
        w: wVol,
      };
      const seenProps = new Set<Hydro3DPropertyKey>(['u', 'v', 'w']);
      for (const prop of hydro3dVolumeProps) {
        if (seenProps.has(prop)) continue;
        seenProps.add(prop);
        const vol = extractHydro3DVolumeF32(engine, wasmExports, prop);
        if (vol) {
          scalars[prop] = vol;
          transfer.push(vol.buffer);
        }
      }
      hydro3dVolume = {
        nx: engine.nx(),
        ny: engine.ny(),
        nz,
        domainDepthM:
          currentScenario.stage2.verticalGrid?.domainDepthM ??
          currentScenario.bathymetry.params?.depth0 ??
          80,
        verticalGridKind: currentScenario.stage2.verticalGrid?.kind ?? 'sigma',
        u: uVol,
        v: vVol,
        w: wVol,
        scalars,
      };
    }
  }

  // Wave 8 v3.2: Attach live 3D hydrostatic RPE/APE & KE energetics telemetry when Stage 2 is enabled
  let hydro3dTelemetry: Hydro3DTelemetrySummary | undefined;
  if (
    currentScenario.stage2?.enabled &&
    typeof engine.hydro3d_telemetry_json === 'function'
  ) {
    try {
      const raw = JSON.parse(engine.hydro3d_telemetry_json()) as Hydro3DTelemetrySummary | null;
      if (raw && typeof raw === 'object' && Number.isFinite(raw.apeJ)) {
        hydro3dTelemetry = raw;
      }
    } catch {
      // Ignore malformed 3D telemetry JSON
    }
  }

  // v5.0/v5.1: Attach native cubed-sphere planetary fields & 2D/3D conservation/zonal-mean telemetry
  let planetaryFields: PlanetaryFieldSnapshot | undefined;
  let planetaryTelemetry: PlanetaryTelemetrySummary | undefined;
  let planetary3dTelemetry: Planetary3DTelemetrySummary | undefined;
  if (
    currentScenario.planetary?.enabled &&
    typeof engine.planetary_enabled === 'function' &&
    engine.planetary_enabled()
  ) {
    const nc = engine.planetary_nc();
    const keys: PlanetaryFieldKey[] = [
      'h',
      'eta',
      'u_east',
      'v_north',
      'speed',
      'vorticity',
      'pv',
      'topo',
      'tracer',
      'mask',
    ];
    const pFields = {} as Record<PlanetaryFieldKey, Float32Array>;
    let allOk = nc > 0;
    for (const k of keys) {
      const arr = extractPlanetaryFieldF32(engine, wasmExports, k);
      if (!arr) {
        allOk = false;
        break;
      }
      pFields[k] = arr;
      transfer.push(arr.buffer);
    }
    if (allOk) {
      planetaryFields = { nc, fields: pFields };
    }
    if (typeof engine.planetary_nz === 'function' && engine.planetary_nz() >= 2) {
      try {
        const raw3d = JSON.parse(
          engine.planetary3d_telemetry_json(),
        ) as Planetary3DTelemetrySummary | null;
        if (raw3d && typeof raw3d === 'object' && Number.isFinite(raw3d.totalMass)) {
          planetary3dTelemetry = raw3d;
        }
      } catch {
        // Ignore malformed 3D planetary telemetry JSON
      }
    } else {
      try {
        const raw = JSON.parse(
          engine.planetary_telemetry_json(),
        ) as PlanetaryTelemetrySummary | null;
        if (raw && typeof raw === 'object' && Number.isFinite(raw.totalMass)) {
          planetaryTelemetry = raw;
        }
      } catch {
        // Ignore malformed planetary telemetry JSON
      }
    }
  }

  const frame: FrameEvent = {
    type: 'FRAME',
    step: Number(engine.step_count()),
    time: Number.isFinite(engine.sim_time()) ? engine.sim_time() : telemetry.time,
    cfl: telemetry.cfl,
    unstable,
    telemetry,
    fields,
    probeSamples,
    stepMs,
    ...(drifters ? { drifters } : {}),
    ...(baroclinicEnergy ? { baroclinicEnergy } : {}),
    ...(hydro3dVolume ? { hydro3dVolume } : {}),
    ...(hydro3dTelemetry ? { hydro3dTelemetry } : {}),
    ...(planetaryFields ? { planetaryFields } : {}),
    ...(planetaryTelemetry ? { planetaryTelemetry } : {}),
    ...(planetary3dTelemetry ? { planetary3dTelemetry } : {}),
  };

  postEvent(frame, transfer);

  if (unstable) {
    stopLoop();
    isUnstable = true;
    const dt = currentScenario.time.dt;
    postStatus(
      'unstable',
      `Numerical instability (NaN/blow-up) detected at step ${frame.step} (CFL=${telemetry.cfl.toFixed(3)}, Δt=${dt}s). Return to Model Builder to reduce Δt or increase viscosity.`,
    );
    return false;
  }

  return true;
}

function scheduleNextTick(): void {
  if (!running || !engine || isUnstable) return;

  const targetIntervalMs = Math.max(4, 1000 / Math.max(1, targetFps));
  const t0 = performance.now();
  const ok = engine.step_n(stepsPerFrame);
  const stepMs = performance.now() - t0;
  const healthy = emitCurrentFrame(stepMs, ok);
  if (!healthy || !running) return;

  const totalMs = performance.now() - t0;
  const delayMs = Math.max(0, Math.round(targetIntervalMs - totalMs));
  loopTimer = setTimeout(scheduleNextTick, delayMs);
}

async function handleInit(scenario: ScenarioConfig): Promise<void> {
  stopLoop();
  isUnstable = false;
  currentScenario = scenario;

  try {
    const exports = await ensureWasmReady();
    const json = JSON.stringify(scenario);

    if (engine) {
      try {
        engine.free();
      } catch {
        // Ignore if already freed
      }
      engine = null;
    }

    engine = new ShelEngine(json);

    const nx = engine.nx();
    const ny = engine.ny();
    const bathymetry = extractFieldF32(engine, exports, 'd');
    const staticMask = extractStaticMask(engine, exports);

    const ready: ReadyEvent = {
      type: 'READY',
      nx,
      ny,
      dx: scenario.grid.dx,
      dy: scenario.grid.dy,
      bathymetry,
      staticMask,
    };
    postEvent(ready, [bathymetry.buffer, staticMask.buffer]);

    const healthy = emitCurrentFrame(0, true);
    if (healthy) {
      postStatus('paused');
    }
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    postStatus('error', `WASM Engine initialization failed: ${msg}`);
  }
}

function handlePlay(nextStepsPerFrame: number, nextTargetFps: number, nextFields: FieldKey[]): void {
  activeFields = nextFields;
  stepsPerFrame = Math.max(1, Math.round(nextStepsPerFrame));
  targetFps = Math.max(1, Math.min(120, nextTargetFps));

  if (!engine) {
    postStatus('error', 'Cannot play before INIT completes.');
    return;
  }
  if (isUnstable) {
    postStatus(
      'unstable',
      'Simulation is in an unstable state. Reset or return to Model Builder to adjust Δt.',
    );
    return;
  }

  if (loopTimer !== null) {
    clearTimeout(loopTimer);
    loopTimer = null;
  }
  running = true;
  postStatus('running');
  loopTimer = setTimeout(scheduleNextTick, 0);
}

function handlePause(): void {
  stopLoop();
  if (!isUnstable) {
    postStatus('paused');
  }
}

function handleStep(count: number, nextFields: FieldKey[]): void {
  stopLoop();
  activeFields = nextFields;
  if (!engine) {
    postStatus('error', 'Cannot step before INIT completes.');
    return;
  }
  if (isUnstable) {
    postStatus(
      'unstable',
      'Simulation is in an unstable state. Reset or return to Model Builder to adjust Δt.',
    );
    return;
  }

  const n = Math.max(1, Math.round(count));
  const t0 = performance.now();
  const ok = engine.step_n(n);
  const stepMs = performance.now() - t0;
  const healthy = emitCurrentFrame(stepMs, ok);
  if (healthy) {
    postStatus('paused');
  }
}

function handleExportSnapshot(): void {
  if (!engine || !wasmExports || !currentScenario) return;
  engine.compute_diagnostics();
  const { telemetry } = sanitizeTelemetry(engine.telemetry_json());

  const snapshotKeys = new Set<FieldKey>([
    'eta',
    'H',
    'd',
    'u_t',
    'v_t',
    'speed',
    'wet_mask',
    ...activeFields,
  ]);
  if (currentScenario.tracer.enabled) {
    snapshotKeys.add('tracer');
  }

  const fields: Partial<Record<FieldKey, number[]>> = {};
  for (const key of snapshotKeys) {
    const arr = extractFieldF32(engine, wasmExports, key);
    fields[key] = Array.from(arr);
  }

  const snapshot: ExportedSnapshot = {
    scenario: currentScenario,
    step: Number(engine.step_count()),
    time: Number.isFinite(engine.sim_time()) ? engine.sim_time() : telemetry.time,
    telemetry,
    fields,
  };
  const event: SnapshotEvent = { type: 'SNAPSHOT', snapshot };
  postEvent(event);
}

// Serialize async INIT with subsequent commands cleanly
let commandQueue: Promise<void> = Promise.resolve();

ctx.onmessage = (ev: MessageEvent<WorkerCommand>) => {
  const cmd = ev.data;
  if (!cmd || typeof cmd !== 'object') return;

  // Immediate stop on PAUSE so running loop yields before queued commands
  if (cmd.type === 'PAUSE') {
    stopLoop();
  }

  commandQueue = commandQueue
    .then(async () => {
      switch (cmd.type) {
        case 'INIT':
          await handleInit(cmd.scenario);
          break;
        case 'PLAY':
          handlePlay(cmd.stepsPerFrame, cmd.targetFps, cmd.activeFields);
          break;
        case 'PAUSE':
          handlePause();
          break;
        case 'STEP':
          handleStep(cmd.count, cmd.activeFields);
          break;
        case 'SET_ACTIVE_FIELDS':
          activeFields = cmd.activeFields;
          break;
        case 'SET_PROBES':
          probes = cmd.probes;
          break;
        case 'EXPORT_SNAPSHOT':
          handleExportSnapshot();
          break;
        case 'SET_RHS_ENABLED':
          if (engine && typeof engine.set_rhs_diagnostics_enabled === 'function') {
            engine.set_rhs_diagnostics_enabled(cmd.enabled);
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
        case 'INJECT_PERTURBATION':
          if (engine && typeof engine.inject_perturbation_json === 'function') {
            engine.inject_perturbation_json(JSON.stringify(cmd.perturbation));
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
        case 'SPAWN_DRIFTERS':
          if (engine && typeof engine.spawn_drifters_json === 'function') {
            const points = cmd.positions.map((p) => [p.x, p.y]);
            engine.spawn_drifters_json(JSON.stringify({ points }));
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
        case 'CLEAR_DRIFTERS':
          if (engine && typeof engine.clear_drifters === 'function') {
            engine.clear_drifters();
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
        case 'SET_HYDRO3D_VOLUME_PROPS':
          hydro3dVolumeProps = Array.isArray(cmd.props) ? cmd.props : [];
          if (engine && !running && !isUnstable && currentScenario?.stage2?.enabled) {
            emitCurrentFrame(0, true);
          }
          break;
        case 'SET_PLANETARY_LAYER_K':
          if (engine && typeof engine.set_planetary_layer_k === 'function') {
            engine.set_planetary_layer_k(Math.max(0, Math.round(cmd.layerK)));
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
        case 'SET_PLANETARY_SOLAR_MULTIPLIER':
          if (engine && typeof engine.set_planetary_solar_multiplier === 'function') {
            engine.set_planetary_solar_multiplier(cmd.solarMultiplier);
            if (!running && !isUnstable) {
              emitCurrentFrame(0, true);
            }
          }
          break;
      }
    })
    .catch((err) => {
      stopLoop();
      const msg = err instanceof Error ? err.message : String(err);
      postStatus('error', `Worker error: ${msg}`);
    });
};
