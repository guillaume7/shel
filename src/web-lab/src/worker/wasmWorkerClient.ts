/**
 * Main-thread client for the dedicated Rust WASM Simulation Web Worker
 * (`sim.worker.ts`) implementing the frozen `SimWorkerClient` / `WorkerProtocol v1` contract.
 */

import type {
  FieldKey,
  LivePerturbation,
  MooringProbeSpec,
  ScenarioConfig,
  SimWorkerClient,
  WorkerCommand,
  WorkerCommandV2,
  WorkerEvent,
} from '../contracts';
import { MockSimWorkerClient } from './mockWorkerClient';

export type WorkerFactory = () => Worker;

export interface WasmSimWorkerClientOptions {
  /** Optional worker constructor override for unit tests. */
  createWorker?: WorkerFactory;
}

export class WasmSimWorkerClient implements SimWorkerClient {
  readonly backendName = 'wasm' as const;

  private worker: Worker | null = null;
  private listeners = new Set<(event: WorkerEvent) => void>();
  private disposed = false;

  constructor(options?: WasmSimWorkerClientOptions) {
    const createWorker =
      options?.createWorker ??
      (() => new Worker(new URL('./sim.worker.ts', import.meta.url), { type: 'module' }));

    try {
      const worker = createWorker();
      worker.onmessage = (ev: MessageEvent<WorkerEvent>) => {
        if (this.disposed || !ev.data) return;
        this.emit(ev.data);
      };
      worker.onerror = (ev: ErrorEvent) => {
        if (this.disposed) return;
        const msg = ev.message || 'Unhandled error inside WASM simulation worker.';
        this.emit({ type: 'STATUS', state: 'error', message: msg });
      };
      worker.onmessageerror = () => {
        if (this.disposed) return;
        this.emit({
          type: 'STATUS',
          state: 'error',
          message: 'Failed to deserialize message from WASM simulation worker.',
        });
      };
      this.worker = worker;
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.worker = null;
      queueMicrotask(() => {
        if (!this.disposed) {
          this.emit({
            type: 'STATUS',
            state: 'error',
            message: `Failed to start WASM Web Worker: ${msg}`,
          });
        }
      });
    }
  }

  init(scenario: ScenarioConfig): void {
    this.post({ type: 'INIT', scenario });
  }

  play(stepsPerFrame: number, targetFps: number, activeFields: FieldKey[]): void {
    this.post({ type: 'PLAY', stepsPerFrame, targetFps, activeFields });
  }

  pause(): void {
    this.post({ type: 'PAUSE' });
  }

  step(count: number, activeFields: FieldKey[]): void {
    this.post({ type: 'STEP', count, activeFields });
  }

  setActiveFields(activeFields: FieldKey[]): void {
    this.post({ type: 'SET_ACTIVE_FIELDS', activeFields });
  }

  setProbes(probes: MooringProbeSpec[]): void {
    this.post({ type: 'SET_PROBES', probes });
  }

  exportSnapshot(): void {
    this.post({ type: 'EXPORT_SNAPSHOT' });
  }

  /** Dispatch CONTRACTS_V2 worker commands (e.g. SET_RHS_ENABLED, INJECT_PERTURBATION). */
  postCommand(cmd: WorkerCommand): void {
    this.post(cmd);
  }

  sendCommand(cmd: WorkerCommandV2): void {
    this.post(cmd);
  }

  injectPerturbation(perturbation: LivePerturbation): void {
    this.post({ type: 'INJECT_PERTURBATION', perturbation });
  }

  spawnDrifters(positions: Array<{ x: number; y: number }>): void {
    this.post({ type: 'SPAWN_DRIFTERS', positions });
  }

  clearDrifters(): void {
    this.post({ type: 'CLEAR_DRIFTERS' });
  }

  subscribe(listener: (event: WorkerEvent) => void): () => void {
    this.listeners.add(listener);
    return () => {
      this.listeners.delete(listener);
    };
  }

  dispose(): void {
    if (this.disposed) return;
    this.disposed = true;
    if (this.worker) {
      this.worker.onmessage = null;
      this.worker.onerror = null;
      this.worker.onmessageerror = null;
      this.worker.terminate();
      this.worker = null;
    }
    this.listeners.clear();
  }

  private post(cmd: WorkerCommand): void {
    if (this.disposed) return;
    if (!this.worker) {
      this.emit({
        type: 'STATUS',
        state: 'error',
        message: 'WASM Web Worker is unavailable in this environment.',
      });
      return;
    }
    this.worker.postMessage(cmd);
  }

  private emit(event: WorkerEvent): void {
    for (const listener of this.listeners) {
      listener(event);
    }
  }
}

export type EngineBackend = 'wasm' | 'mock';

/**
 * Instantiate the requested simulation worker client.
 * Defaults to real Rust WASM Web Worker in browser environments and falls back
 * cleanly to `MockSimWorkerClient` if Web Workers are unavailable (e.g. jsdom).
 */
export function createSimWorkerClient(backend: EngineBackend = 'wasm'): SimWorkerClient {
  if (backend === 'mock' || typeof Worker === 'undefined') {
    return new MockSimWorkerClient();
  }
  return new WasmSimWorkerClient();
}
