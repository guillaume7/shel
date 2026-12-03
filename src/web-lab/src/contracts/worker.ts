/**
 * Frozen WorkerProtocol v1 contract between UI main thread and Simulation Web Worker.
 */

import type { ScenarioConfig } from './scenario';

export type FieldKey =
  | 'eta'
  | 'H'
  | 'd'
  | 'u_t'
  | 'v_t'
  | 'speed'
  | 'curl_t'
  | 'divergence_t'
  | 'strechrate_t'
  | 'shearrate_t'
  | 'okubo_weiss'
  | 'pv_t'
  | 'tracer'
  | 'wet_mask';

export const FIELD_ID_MAP: Record<FieldKey, number> = {
  eta: 0,
  H: 1,
  d: 2,
  u_t: 3,
  v_t: 4,
  speed: 5,
  curl_t: 6,
  divergence_t: 7,
  strechrate_t: 8,
  shearrate_t: 9,
  okubo_weiss: 10,
  pv_t: 11,
  tracer: 12,
  wet_mask: 13,
};

export interface ScalarTelemetry {
  step: number;
  time: number;
  volume: number;
  totalVolume: number;
  kineticEnergy: number;
  potentialEnergy: number;
  totalEnergy: number;
  enstrophy: number;
  sqStrain: number;
  okuboWeiss: number;
  momentumU: number;
  momentumV: number;
  maxEta: number;
  minEta: number;
  maxSpeed: number;
  cfl: number;
  wetCellFraction: number;
  tracerMass: number;
}

export interface MooringProbeSpec {
  id: string;
  label: string;
  ix: number;
  iy: number;
  color: string;
}

export interface ProbeSample {
  time: number;
  eta: number;
  h: number;
  u: number;
  v: number;
  speed: number;
  pv: number;
  tracer: number;
  wet: boolean;
}

export interface ReadyEvent {
  type: 'READY';
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  bathymetry: Float32Array;
  staticMask: Uint8Array;
}

export interface FrameEvent {
  type: 'FRAME';
  step: number;
  time: number;
  cfl: number;
  unstable: boolean;
  telemetry: ScalarTelemetry;
  fields: Partial<Record<FieldKey, Float32Array>>;
  probeSamples: Record<string, ProbeSample>;
  stepMs: number;
}

export interface StatusEvent {
  type: 'STATUS';
  state: 'idle' | 'running' | 'paused' | 'unstable' | 'error';
  message?: string;
}

export interface ExportedSnapshot {
  scenario: ScenarioConfig;
  step: number;
  time: number;
  telemetry: ScalarTelemetry;
  fields: Partial<Record<FieldKey, number[]>>;
}

export interface SnapshotEvent {
  type: 'SNAPSHOT';
  snapshot: ExportedSnapshot;
}

export type WorkerEvent = ReadyEvent | FrameEvent | StatusEvent | SnapshotEvent;

export type WorkerCommand =
  | { type: 'INIT'; scenario: ScenarioConfig }
  | { type: 'PLAY'; stepsPerFrame: number; targetFps: number; activeFields: FieldKey[] }
  | { type: 'PAUSE' }
  | { type: 'STEP'; count: number; activeFields: FieldKey[] }
  | { type: 'SET_ACTIVE_FIELDS'; activeFields: FieldKey[] }
  | { type: 'SET_PROBES'; probes: MooringProbeSpec[] }
  | { type: 'EXPORT_SNAPSHOT' };

export interface SimWorkerClient {
  readonly backendName: 'mock' | 'wasm';
  init(scenario: ScenarioConfig): void;
  play(stepsPerFrame: number, targetFps: number, activeFields: FieldKey[]): void;
  pause(): void;
  step(count: number, activeFields: FieldKey[]): void;
  setActiveFields(activeFields: FieldKey[]): void;
  setProbes(probes: MooringProbeSpec[]): void;
  exportSnapshot(): void;
  subscribe(listener: (event: WorkerEvent) => void): () => void;
  dispose(): void;
}
