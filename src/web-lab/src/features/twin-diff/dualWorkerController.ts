/**
 * Lock-step Dual-Worker Controller for Twin-Engine Split-Screen A/B Diff Mode.
 *
 * Orchestrates two independent `SimWorkerClient` instances (`clientA` and `clientB`),
 * guaranteeing strict `stepA === stepB` synchronization before emitting paired frames,
 * computing wet-cell difference fields and norms (`l2Abs`, `l2Rel`, `lInf`, `signedBias`),
 * and cleanly disposing both workers with zero leaked listeners.
 */

import type {
  FieldKey,
  FrameEvent,
  ReadyEvent,
  ScenarioConfig,
  SimWorkerClient,
  WorkerEvent,
} from '../../contracts';
import { createSimWorkerClient } from '../../worker/wasmWorkerClient';

export type SimWorkerClientFactory = () => SimWorkerClient;

export interface DiffMetrics {
  /** Root-mean-square L2 norm over wet cells: sqrt(mean((A - B)^2)) */
  l2Abs: number;
  /** Relative L2 norm over wet cells: ||A - B||_2 / ||A||_2 */
  l2Rel: number;
  /** Maximum absolute pointwise difference over wet cells: max |A - B| */
  lInf: number;
  /** Mean signed bias over wet cells: mean(A - B) */
  signedBias: number;
  /** Number of wet cells included in the statistics */
  wetCellCount: number;
  minA: number;
  maxA: number;
  minB: number;
  maxB: number;
  maxAbsDiff: number;
}

export interface DualFrameSnapshot {
  step: number;
  stepA: number;
  stepB: number;
  time: number;
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  staticMask: Uint8Array | null;
  bathymetry: Float32Array | null;
  frameA: FrameEvent;
  frameB: FrameEvent;
  primaryField: FieldKey;
  diffField: Float32Array;
  metrics: DiffMetrics;
  unstableA: boolean;
  unstableB: boolean;
}

export interface DualTelemetrySample {
  step: number;
  time: number;
  teA: number;
  teB: number;
  keA: number;
  keB: number;
  peA: number;
  peB: number;
  enstrophyA: number;
  enstrophyB: number;
  l2Abs: number;
  l2Rel: number;
  lInf: number;
  signedBias: number;
  /** Optional 3D baroclinic energetics & wall-clock step timings for paper CSV export */
  apeA?: number;
  apeB?: number;
  deltaRpeA?: number;
  deltaRpeB?: number;
  mNumA?: number;
  mNumB?: number;
  bcKeA?: number;
  bcKeB?: number;
  stepMsA?: number;
  stepMsB?: number;
}

export type DualControllerStatus =
  | 'idle'
  | 'initializing'
  | 'paused'
  | 'running'
  | 'unstable'
  | 'error';

export interface DualControllerState {
  status: DualControllerStatus;
  errorMessage?: string;
  readyA: boolean;
  readyB: boolean;
  latest: DualFrameSnapshot | null;
  history: DualTelemetrySample[];
  primaryField: FieldKey;
  stepsPerBatch: number;
}

export interface DualWorkerControllerOptions {
  /** Factory for creating the two SimWorkerClient instances. Defaults to WASM worker client. */
  createClient?: SimWorkerClientFactory;
  /** Number of time steps per lock-step batch (default: 4). */
  stepsPerBatch?: number;
  /** Target lock-step frame rate while playing (default: 30). */
  targetFps?: number;
  /** Fields requested from both workers on every step. */
  activeFields?: FieldKey[];
  /** Primary field used for diffField & error metrics (default: 'eta'). */
  primaryField?: FieldKey;
  /** Maximum telemetry history samples retained (default: 1500). */
  maxHistory?: number;
}

export interface DualWorkerController {
  readonly clientA: SimWorkerClient;
  readonly clientB: SimWorkerClient;
  init(scenarioA: ScenarioConfig, scenarioB: ScenarioConfig): void;
  play(): void;
  pause(): void;
  stepOnce(count?: number): void;
  /** Dispatch a single lock-step batch and resolve when both workers return matching `step`. */
  stepAndWait(count?: number): Promise<DualFrameSnapshot>;
  setPrimaryField(field: FieldKey): void;
  setStepsPerBatch(steps: number): void;
  getState(): DualControllerState;
  subscribe(listener: (state: DualControllerState) => void): () => void;
  dispose(): void;
}

export const DEFAULT_TWIN_ACTIVE_FIELDS: FieldKey[] = [
  'eta',
  'H',
  'u_t',
  'v_t',
  'speed',
  'curl_t',
  'pv_t',
  'okubo_weiss',
  'tracer',
  'wet_mask',
];

/**
 * Pure helper computing `diffField = fieldA - fieldB` and quantitative error norms
 * over wet cells. Masked land / mutually dry cells are zeroed in `diffField`.
 */
export function computeFieldDiff(
  fieldA: Float32Array,
  fieldB: Float32Array,
  options?: {
    wetMaskA?: Float32Array | null;
    wetMaskB?: Float32Array | null;
    staticMask?: Uint8Array | null;
  },
): { diffField: Float32Array; metrics: DiffMetrics } {
  const n = Math.min(fieldA.length, fieldB.length);
  const diffField = new Float32Array(n);
  const wetMaskA = options?.wetMaskA ?? null;
  const wetMaskB = options?.wetMaskB ?? null;
  const staticMask = options?.staticMask ?? null;

  let sumSqDiff = 0;
  let sumSqA = 0;
  let sumDiff = 0;
  let maxAbsDiff = 0;
  let wetCount = 0;
  let minA = Infinity;
  let maxA = -Infinity;
  let minB = Infinity;
  let maxB = -Infinity;

  for (let i = 0; i < n; i++) {
    if (staticMask && staticMask[i] === 0) {
      diffField[i] = 0;
      continue;
    }
    if (wetMaskA || wetMaskB) {
      const wetA = wetMaskA ? wetMaskA[i] >= 0.5 : true;
      const wetB = wetMaskB ? wetMaskB[i] >= 0.5 : true;
      if (!wetA && !wetB) {
        diffField[i] = 0;
        continue;
      }
    }

    const a = fieldA[i];
    const b = fieldB[i];
    if (!Number.isFinite(a) || !Number.isFinite(b)) {
      diffField[i] = 0;
      continue;
    }

    const d = a - b;
    diffField[i] = d;
    const absD = Math.abs(d);
    if (absD > maxAbsDiff) maxAbsDiff = absD;
    sumSqDiff += d * d;
    sumSqA += a * a;
    sumDiff += d;
    if (a < minA) minA = a;
    if (a > maxA) maxA = a;
    if (b < minB) minB = b;
    if (b > maxB) maxB = b;
    wetCount++;
  }

  if (wetCount === 0) {
    return {
      diffField,
      metrics: {
        l2Abs: 0,
        l2Rel: 0,
        lInf: 0,
        signedBias: 0,
        wetCellCount: 0,
        minA: 0,
        maxA: 0,
        minB: 0,
        maxB: 0,
        maxAbsDiff: 0,
      },
    };
  }

  const l2Abs = Math.sqrt(sumSqDiff / wetCount);
  const l2Rel =
    sumSqA > 1e-30 ? Math.sqrt(sumSqDiff / sumSqA) : sumSqDiff > 0 ? 1 : 0;

  return {
    diffField,
    metrics: {
      l2Abs,
      l2Rel,
      lInf: maxAbsDiff,
      signedBias: sumDiff / wetCount,
      wetCellCount: wetCount,
      minA,
      maxA,
      minB,
      maxB,
      maxAbsDiff,
    },
  };
}

interface PendingWaiter {
  targetMinStep: number;
  resolve: (snapshot: DualFrameSnapshot) => void;
  reject: (err: Error) => void;
}

/**
 * Create a lock-step dual-worker controller managing two independent `SimWorkerClient` instances.
 */
export function createDualWorkerController(
  options: DualWorkerControllerOptions = {},
): DualWorkerController {
  const createClient: SimWorkerClientFactory =
    options.createClient ?? (() => createSimWorkerClient('wasm'));

  const clientA = createClient();
  const clientB = createClient();

  let stepsPerBatch = Math.max(1, options.stepsPerBatch ?? 4);
  const targetFps = Math.max(1, options.targetFps ?? 30);
  const maxHistory = Math.max(10, options.maxHistory ?? 1500);
  let activeFields: FieldKey[] = Array.from(
    new Set([...(options.activeFields ?? DEFAULT_TWIN_ACTIVE_FIELDS), 'wet_mask']),
  );
  let primaryField: FieldKey = options.primaryField ?? 'eta';

  let disposed = false;
  let playing = false;
  let inFlightStep = false;
  let nextTickTimer: ReturnType<typeof setTimeout> | null = null;
  let lastDispatchMs = 0;

  let readyEventA: ReadyEvent | null = null;
  let readyEventB: ReadyEvent | null = null;
  const pendingFramesA = new Map<number, FrameEvent>();
  const pendingFramesB = new Map<number, FrameEvent>();

  let state: DualControllerState = {
    status: 'idle',
    readyA: false,
    readyB: false,
    latest: null,
    history: [],
    primaryField,
    stepsPerBatch,
  };

  const listeners = new Set<(next: DualControllerState) => void>();
  const waiters: PendingWaiter[] = [];

  const clearTimer = () => {
    if (nextTickTimer !== null) {
      clearTimeout(nextTickTimer);
      nextTickTimer = null;
    }
  };

  const rejectAllWaiters = (reason: string) => {
    while (waiters.length > 0) {
      const w = waiters.shift()!;
      w.reject(new Error(reason));
    }
  };

  const emitState = () => {
    if (disposed) return;
    const snapshot: DualControllerState = { ...state };
    for (const fn of listeners) {
      fn(snapshot);
    }
  };

  const ensureFieldInActive = (field: FieldKey) => {
    if (!activeFields.includes(field)) {
      activeFields = [...activeFields, field];
      clientA.setActiveFields(activeFields);
      clientB.setActiveFields(activeFields);
    }
  };

  const buildSnapshot = (frameA: FrameEvent, frameB: FrameEvent): DualFrameSnapshot => {
    const nx = readyEventA?.nx ?? readyEventB?.nx ?? 0;
    const ny = readyEventA?.ny ?? readyEventB?.ny ?? 0;
    const dx = readyEventA?.dx ?? readyEventB?.dx ?? 1;
    const dy = readyEventA?.dy ?? readyEventB?.dy ?? 1;
    const staticMask = readyEventA?.staticMask ?? readyEventB?.staticMask ?? null;
    const bathymetry = readyEventA?.bathymetry ?? readyEventB?.bathymetry ?? null;

    const arrA = frameA.fields[primaryField] ?? frameA.fields.eta ?? new Float32Array(nx * ny);
    const arrB = frameB.fields[primaryField] ?? frameB.fields.eta ?? new Float32Array(nx * ny);
    const { diffField, metrics } = computeFieldDiff(arrA, arrB, {
      wetMaskA: frameA.fields.wet_mask ?? null,
      wetMaskB: frameB.fields.wet_mask ?? null,
      staticMask,
    });

    return {
      step: frameA.step,
      stepA: frameA.step,
      stepB: frameB.step,
      time: frameA.time,
      nx,
      ny,
      dx,
      dy,
      staticMask,
      bathymetry,
      frameA,
      frameB,
      primaryField,
      diffField,
      metrics,
      unstableA: frameA.unstable,
      unstableB: frameB.unstable,
    };
  };

  const dispatchLockStepBatch = (count: number) => {
    if (disposed || inFlightStep) return;
    if (!readyEventA || !readyEventB) return;
    if (state.status === 'unstable' || state.status === 'error') return;

    inFlightStep = true;
    lastDispatchMs = Date.now();
    const k = Math.max(1, Math.round(count));
    clientA.step(k, activeFields);
    clientB.step(k, activeFields);
  };

  const scheduleNextPlayBatch = () => {
    clearTimer();
    if (!playing || disposed) return;
    if (state.status === 'unstable' || state.status === 'error') {
      playing = false;
      return;
    }
    const frameBudgetMs = Math.max(16, Math.round(1000 / targetFps));
    const elapsed = Date.now() - lastDispatchMs;
    const delay = Math.max(0, frameBudgetMs - elapsed);
    nextTickTimer = setTimeout(() => {
      nextTickTimer = null;
      if (!playing || disposed) return;
      dispatchLockStepBatch(stepsPerBatch);
    }, delay);
  };

  const tryPairFrames = (step: number) => {
    const frameA = pendingFramesA.get(step);
    const frameB = pendingFramesB.get(step);
    if (!frameA || !frameB) return;

    pendingFramesA.delete(step);
    pendingFramesB.delete(step);
    inFlightStep = false;

    const snapshot = buildSnapshot(frameA, frameB);
    const sample: DualTelemetrySample = {
      step: snapshot.step,
      time: snapshot.time,
      teA: frameA.telemetry.totalEnergy,
      teB: frameB.telemetry.totalEnergy,
      keA: frameA.telemetry.kineticEnergy,
      keB: frameB.telemetry.kineticEnergy,
      peA: frameA.telemetry.potentialEnergy,
      peB: frameB.telemetry.potentialEnergy,
      enstrophyA: frameA.telemetry.enstrophy,
      enstrophyB: frameB.telemetry.enstrophy,
      l2Abs: snapshot.metrics.l2Abs,
      l2Rel: snapshot.metrics.l2Rel,
      lInf: snapshot.metrics.lInf,
      signedBias: snapshot.metrics.signedBias,
      apeA: frameA.hydro3dTelemetry?.apeJ,
      apeB: frameB.hydro3dTelemetry?.apeJ,
      deltaRpeA: frameA.hydro3dTelemetry?.deltaRpeJ,
      deltaRpeB: frameB.hydro3dTelemetry?.deltaRpeJ,
      mNumA: frameA.hydro3dTelemetry?.rpeMixingRateW,
      mNumB: frameB.hydro3dTelemetry?.rpeMixingRateW,
      bcKeA: frameA.hydro3dTelemetry?.baroclinicKeJ,
      bcKeB: frameB.hydro3dTelemetry?.baroclinicKeJ,
      stepMsA: frameA.stepMs,
      stepMsB: frameB.stepMs,
    };

    const nextHistory =
      state.history.length >= maxHistory
        ? [...state.history.slice(state.history.length - maxHistory + 1), sample]
        : [...state.history, sample];

    const isUnstable = frameA.unstable || frameB.unstable;
    if (isUnstable) {
      playing = false;
      clearTimer();
    }

    state = {
      ...state,
      status: isUnstable ? 'unstable' : playing ? 'running' : 'paused',
      errorMessage: isUnstable
        ? `Instability detected at step ${snapshot.step} (${
            frameA.unstable && frameB.unstable
              ? 'Models A & B'
              : frameA.unstable
                ? 'Model A'
                : 'Model B'
          }).`
        : state.errorMessage,
      latest: snapshot,
      history: nextHistory,
    };

    emitState();

    // Resolve any pending stepAndWait promises whose target step was reached
    for (let i = waiters.length - 1; i >= 0; i--) {
      if (snapshot.step >= waiters[i].targetMinStep) {
        const [w] = waiters.splice(i, 1);
        w.resolve(snapshot);
      }
    }

    if (playing && !isUnstable) {
      scheduleNextPlayBatch();
    }
  };

  const handleWorkerEvent = (side: 'A' | 'B', event: WorkerEvent) => {
    if (disposed) return;

    if (event.type === 'READY') {
      if (side === 'A') {
        readyEventA = event;
      } else {
        readyEventB = event;
      }
      state = {
        ...state,
        readyA: Boolean(readyEventA),
        readyB: Boolean(readyEventB),
        status:
          readyEventA && readyEventB
            ? playing
              ? 'running'
              : 'paused'
            : 'initializing',
      };
      emitState();
      return;
    }

    if (event.type === 'FRAME') {
      if (side === 'A') {
        pendingFramesA.set(event.step, event);
      } else {
        pendingFramesB.set(event.step, event);
      }
      tryPairFrames(event.step);
      return;
    }

    if (event.type === 'STATUS') {
      if (event.state === 'error' || event.state === 'unstable') {
        playing = false;
        inFlightStep = false;
        clearTimer();
        const msg = `[Model ${side}] ${event.message ?? `Worker entered ${event.state} state.`}`;
        state = {
          ...state,
          status: event.state,
          errorMessage: msg,
        };
        emitState();
        rejectAllWaiters(msg);
      }
    }
  };

  const unsubA = clientA.subscribe((ev) => handleWorkerEvent('A', ev));
  const unsubB = clientB.subscribe((ev) => handleWorkerEvent('B', ev));

  return {
    clientA,
    clientB,

    init(scenarioA: ScenarioConfig, scenarioB: ScenarioConfig) {
      if (disposed) return;
      playing = false;
      inFlightStep = false;
      clearTimer();
      rejectAllWaiters('Dual controller re-initialized');

      readyEventA = null;
      readyEventB = null;
      pendingFramesA.clear();
      pendingFramesB.clear();

      state = {
        status: 'initializing',
        errorMessage: undefined,
        readyA: false,
        readyB: false,
        latest: null,
        history: [],
        primaryField,
        stepsPerBatch,
      };
      emitState();

      clientA.setActiveFields(activeFields);
      clientB.setActiveFields(activeFields);
      clientA.init(scenarioA);
      clientB.init(scenarioB);
    },

    play() {
      if (disposed) return;
      if (state.status === 'unstable' || state.status === 'error') return;
      if (!readyEventA || !readyEventB) return;
      playing = true;
      state = { ...state, status: 'running' };
      emitState();
      if (!inFlightStep) {
        dispatchLockStepBatch(stepsPerBatch);
      }
    },

    pause() {
      if (disposed) return;
      playing = false;
      clearTimer();
      if (state.status === 'running') {
        state = { ...state, status: 'paused' };
        emitState();
      }
    },

    stepOnce(count = stepsPerBatch) {
      if (disposed) return;
      playing = false;
      clearTimer();
      dispatchLockStepBatch(count);
    },

    stepAndWait(count = stepsPerBatch): Promise<DualFrameSnapshot> {
      if (disposed) {
        return Promise.reject(new Error('Dual controller is disposed'));
      }
      if (!readyEventA || !readyEventB) {
        return Promise.reject(new Error('Dual workers are not ready'));
      }
      const k = Math.max(1, Math.round(count));
      const currentStep = state.latest?.step ?? 0;
      const targetMinStep = currentStep + k;

      return new Promise<DualFrameSnapshot>((resolve, reject) => {
        waiters.push({ targetMinStep, resolve, reject });
        playing = false;
        clearTimer();
        dispatchLockStepBatch(k);
      });
    },

    setPrimaryField(field: FieldKey) {
      if (disposed) return;
      primaryField = field;
      ensureFieldInActive(field);

      if (state.latest) {
        const recomputed = buildSnapshot(state.latest.frameA, state.latest.frameB);
        state = {
          ...state,
          primaryField,
          latest: recomputed,
        };
      } else {
        state = { ...state, primaryField };
      }
      emitState();
    },

    setStepsPerBatch(steps: number) {
      if (disposed) return;
      stepsPerBatch = Math.max(1, Math.round(steps));
      state = { ...state, stepsPerBatch };
      emitState();
    },

    getState(): DualControllerState {
      return { ...state };
    },

    subscribe(listener: (next: DualControllerState) => void): () => void {
      if (disposed) return () => {};
      listeners.add(listener);
      return () => {
        listeners.delete(listener);
      };
    },

    dispose() {
      if (disposed) return;
      disposed = true;
      playing = false;
      inFlightStep = false;
      clearTimer();
      rejectAllWaiters('Dual controller disposed');
      unsubA();
      unsubB();
      clientA.dispose();
      clientB.dispose();
      pendingFramesA.clear();
      pendingFramesB.clear();
      listeners.clear();
    },
  };
}
