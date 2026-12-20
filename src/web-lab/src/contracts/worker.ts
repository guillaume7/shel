/**
 * Frozen WorkerProtocol v1 contract between UI main thread and Simulation Web Worker.
 */

import type { ScenarioConfig } from './scenario';

export type CoreFieldKey =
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

export type RhsFieldKey =
  | 'rhs_pg_x'
  | 'rhs_pg_y'
  | 'rhs_cor_x'
  | 'rhs_cor_y'
  | 'rhs_adv_x'
  | 'rhs_adv_y'
  | 'rhs_visc_x'
  | 'rhs_visc_y'
  | 'rhs_wind_x'
  | 'rhs_wind_y'
  | 'rhs_bot_x'
  | 'rhs_bot_y'
  | 'geostrophic_residual'
  | 'rossby_local';

export type BaroclinicFieldKey =
  | 'eta2'
  | 'h1'
  | 'h2'
  | 'u2_t'
  | 'v2_t'
  | 'baroclinic_shear'
  | 'pv_layer1'
  | 'pv_layer2';

export type Hydro3DFieldKey =
  | 'u_surf_3d'
  | 'v_surf_3d'
  | 'u_bot_3d'
  | 'v_bot_3d'
  | 'w_mid_3d'
  | 'temp_surf_3d'
  | 'salt_surf_3d'
  | 'rho_prime_3d';

/** Full 3D volumetric property keys packed via `ShelEngine::pack_hydro3d_volume_f32`. */
export type Hydro3DPropertyKey =
  | 'u'
  | 'v'
  | 'w'
  | 'speed'
  | 'temp'
  | 'salt'
  | 'rho_prime'
  | 'nu_v'
  | 'vorticity';

export const HYDRO3D_PROP_ID_MAP: Record<Hydro3DPropertyKey, number> = {
  u: 0,
  v: 1,
  w: 2,
  speed: 3,
  temp: 4,
  salt: 5,
  rho_prime: 6,
  nu_v: 7,
  vorticity: 8,
};

export interface Hydro3DVolumeSnapshot {
  nx: number;
  ny: number;
  nz: number;
  domainDepthM: number;
  /** Vertical coordinate kind (`cartesian` packs surface-down with NaN bedrock; `sigma` stretches bed-to-surface). */
  verticalGridKind?: 'sigma' | 'cartesian' | 'sigma_top';
  /** Dense [nz * ny * nx] T-centered velocities (k=0 seabed .. nz-1 surface), NaN on land/rock. */
  u: Float32Array;
  v: Float32Array;
  w: Float32Array;
  /** Dense [nz * ny * nx] requested 3D scalar volumes (transferred zero-copy). */
  scalars: Partial<Record<Hydro3DPropertyKey, Float32Array>>;
}

export type FieldKey = CoreFieldKey | RhsFieldKey | BaroclinicFieldKey | Hydro3DFieldKey;

export const FIELD_ID_MAP: Record<FieldKey, number> = {
  // v1 immutable block (0..13)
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
  // A4 RHS Force-Balance block (20..33)
  rhs_pg_x: 20,
  rhs_pg_y: 21,
  rhs_cor_x: 22,
  rhs_cor_y: 23,
  rhs_adv_x: 24,
  rhs_adv_y: 25,
  rhs_visc_x: 26,
  rhs_visc_y: 27,
  rhs_wind_x: 28,
  rhs_wind_y: 29,
  rhs_bot_x: 30,
  rhs_bot_y: 31,
  geostrophic_residual: 32,
  rossby_local: 33,
  // B4 2-Layer Baroclinic block (40..47)
  eta2: 40,
  h1: 41,
  h2: 42,
  u2_t: 43,
  v2_t: 44,
  baroclinic_shear: 45,
  pv_layer1: 46,
  pv_layer2: 47,
  // Wave 8 Stage 2 Full 3D Hydrostatic CSR block (90..97)
  u_surf_3d: 90,
  v_surf_3d: 91,
  u_bot_3d: 92,
  v_bot_3d: 93,
  w_mid_3d: 94,
  temp_surf_3d: 95,
  salt_surf_3d: 96,
  rho_prime_3d: 97,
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

export interface DrifterSnapshot {
  /** Interleaved [x0, y0, x1, y1, ...] in meters */
  positions: Float32Array;
  /** Per-drifter sampled Okubo-Weiss Q for elliptic/hyperbolic coloring */
  okuboWeiss: Float32Array;
  /** Alive flag (1 = wet interior, 0 = exited/grounded) */
  alive: Uint8Array;
  count: number;
}

export interface BaroclinicEnergyTelemetry {
  apeInternal: number;
  ke1: number;
  ke2: number;
  rdInternal: number;
}

export interface CylinderAdjustmentAnalyticalSummary {
  r0M: number;
  h0M: number;
  deltaRhoKgM3: number;
  gPrimeMs2: number;
  rdM: number;
  burgerNumber: number;
  ape0ExactJ: number;
  ape0WideJ: number;
  rfM: number;
  rfOverR0: number;
  hCenterM: number;
  apeInfJ: number;
  keInfJ: number;
  waveLossJ: number;
  apeRetentionFrac: number;
  keConversionFrac: number;
  waveLossFrac: number;
}

export interface Hydro3DTelemetrySummary {
  time: number;
  nzMax: number;
  baroclinicEnabled: boolean;
  barotropicKeJ: number;
  baroclinicKeJ: number;
  peAnomJ: number;
  rpeAnomJ: number;
  apeJ: number;
  peAbsJ: number;
  rpeAbsJ: number;
  rpe0AnomJ: number;
  ape0J: number;
  deltaRpeJ: number;
  rpeMixingRateW: number;
  mixedLayerDepthM: number;
  surfaceVorticityCenterS1: number;
  bottomVorticityCenterS1: number;
  analyticalCylinder?: CylinderAdjustmentAnalyticalSummary;
  nonHydrostaticEnabled?: boolean;
  nhLastIters?: number;
  nhLastDivLinf?: number;
}

/** v5.0 (CONTRACTS_V4): Planetary cubed-sphere packed field keys (`pack_planetary_field_f32`). */
export type PlanetaryFieldKey =
  | 'h'
  | 'eta'
  | 'u_east'
  | 'v_north'
  | 'speed'
  | 'vorticity'
  | 'pv'
  | 'topo'
  | 'tracer'
  | 'mask';

export const PLANETARY_FIELD_ID_MAP: Record<PlanetaryFieldKey, number> = {
  h: 0,
  eta: 1,
  u_east: 2,
  v_north: 3,
  speed: 4,
  vorticity: 5,
  pv: 6,
  topo: 7,
  tracer: 8,
  mask: 9,
};

export interface PlanetaryFieldSnapshot {
  nc: number;
  fields: Record<PlanetaryFieldKey, Float32Array>;
}

export interface PlanetaryTelemetrySummary {
  time: number;
  step: number;
  nc: number;
  preset: string;
  radiusM: number;
  omegaRadS: number;
  gravityMs2: number;
  meanDepthM: number;
  totalMass: number;
  relMassDrift: number;
  kineticEnergy: number;
  potentialEnergy: number;
  totalEnergy: number;
  relEnergyDrift: number;
  enstrophy: number;
  axialAngularMomentum: number;
  maxSpeed: number;
  minH: number;
  maxH: number;
  minEta: number;
  maxEta: number;
  cfl: number;
  oceanFraction: number;
  w2L2Error?: number;
  latDeg: number[];
  zonalMeanU: number[];
  zonalMeanH: number[];
  zonalMeanVort: number[];
  heapBytes: number;
}

/** v5.1 (Phase 2): 3D Baroclinic Planetary GCM telemetry & `[nz x 36]` meridional cross-sections. */
export interface Planetary3DTelemetrySummary {
  time: number;
  step: number;
  nc: number;
  nz: number;
  mode: 'atmosphere_sigma' | 'ocean_boussinesq';
  preset: string;
  radiusM: number;
  omegaRadS: number;
  gravityMs2: number;
  totalMass: number;
  relMassDrift: number;
  kineticEnergy: number;
  eddyKe: number;
  maxSpeed: number;
  minTemp: number;
  maxTemp: number;
  minSurface: number;
  maxSurface: number;
  cfl: number;
  oceanFraction: number;
  maxOverturningPsi: number;
  enableMoisture?: boolean;
  enableSeaIce?: boolean;
  solarMultiplier?: number;
  globalMeanTempK?: number;
  meanPrecipMmDay?: number;
  maxPrecipMmDay?: number;
  globalIceFraction?: number;
  levelLabels: string[];
  levelCoords: number[];
  latDeg: number[];
  zonalMeanU2d: number[];
  zonalMeanT2d: number[];
  zonalMeanPsi2d: number[];
  zonalMeanPrecip?: number[];
  zonalMeanIce?: number[];
  heapBytes: number;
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
  drifters?: DrifterSnapshot;
  baroclinicEnergy?: BaroclinicEnergyTelemetry;
  /** Wave 8 v3.1: Full 3D hydrostatic/baroclinic volume arrays for layer stepping, 2D vertical slices, 3D isosurfaces & 3D vectors. */
  hydro3dVolume?: Hydro3DVolumeSnapshot;
  /** Wave 8 v3.2: Live 3D hydrostatic energetics (APE, RPE, ΔRPE, M_num, KE_BC, KE_BT, analytical Bessel cylinder). */
  hydro3dTelemetry?: Hydro3DTelemetrySummary;
  /** v5.0/v5.1: Native [6 * nc * nc] cubed-sphere planetary fields for 3D Globe rendering. */
  planetaryFields?: PlanetaryFieldSnapshot;
  /** v5.0: Live 2D planetary conservation & 36-bin zonal-mean meridional telemetry. */
  planetaryTelemetry?: PlanetaryTelemetrySummary;
  /** v5.1: Live 3D Baroclinic Planetary GCM telemetry & [nz x 36] meridional cross-sections. */
  planetary3dTelemetry?: Planetary3DTelemetrySummary;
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

export type LivePerturbation =
  | {
      kind: 'eta_pulse';
      xMeters: number;
      yMeters: number;
      amplitudeM: number;
      sigmaM: number;
    }
  | {
      kind: 'tracer_plume';
      xMeters: number;
      yMeters: number;
      concentration: number;
      sigmaM: number;
    }
  | {
      kind: 'moving_cyclone';
      active: boolean;
      xMeters: number;
      yMeters: number;
      vxMs: number;
      vyMs: number;
      maxWindMs: number;
      radiusMaxWindM: number;
      pressureDropHpa: number;
    };

export type WorkerCommandV2 =
  | { type: 'INJECT_PERTURBATION'; perturbation: LivePerturbation }
  | { type: 'SPAWN_DRIFTERS'; positions: Array<{ x: number; y: number }> }
  | { type: 'CLEAR_DRIFTERS' }
  | { type: 'SET_RHS_ENABLED'; enabled: boolean }
  | { type: 'SET_HYDRO3D_VOLUME_PROPS'; props: Hydro3DPropertyKey[] }
  | { type: 'SET_PLANETARY_LAYER_K'; layerK: number }
  | { type: 'SET_PLANETARY_SOLAR_MULTIPLIER'; solarMultiplier: number };

export type WorkerCommand =
  | { type: 'INIT'; scenario: ScenarioConfig }
  | { type: 'PLAY'; stepsPerFrame: number; targetFps: number; activeFields: FieldKey[] }
  | { type: 'PAUSE' }
  | { type: 'STEP'; count: number; activeFields: FieldKey[] }
  | { type: 'SET_ACTIVE_FIELDS'; activeFields: FieldKey[] }
  | { type: 'SET_PROBES'; probes: MooringProbeSpec[] }
  | { type: 'EXPORT_SNAPSHOT' }
  | WorkerCommandV2;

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
