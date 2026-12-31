/**
 * Unified AI-Handle Command Bus (`ShelLabAiBridge`, `schemaVersion: 'shel-ai-handles/v1'`).
 *
 * Implements all 30 canonical core handles across 5 categories:
 * - Navigation & Guidance (`lab.*`)
 * - Scenario Setup, Tuning & Validation (`scenario.*`)
 * - Simulation Execution (`sim.*`)
 * - Telemetry, Probing & Viewports (`telemetry.*`)
 * - Input & Output Data Export (`data.*`)
 *
 * Decoupled from React internals via `LabControlAdapter` so every handle can be
 * tested deterministically in isolation and shared cleanly between `window.__SHEL_LAB__`,
 * Stream X2 CLI / WebMCP, Stream X3 Second Brain, and Stream X4 BYOK AI Assistant.
 */

import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import {
  analyzeScenarioWbbPrognostic,
  buildWbbObcPatch,
  type ObcSideKey,
  type WbbObcTelemetry,
} from '../wbb-obc-tuner';
import {
  FIELD_ID_MAP,
  type AiHandleDefinition,
  type AiHandleDescriptor,
  type AiHandleResult,
  type BoundaryKind,
  type FieldKey,
  type FrameEvent,
  type JsonSchema,
  type LabSnapshotSummary,
  type MooringProbeSpec,
  type OpenBcScheme,
  type ScalarTelemetry,
  type ScenarioConfig,
  type ShelAiEvent,
  type ShelLabAiBridge,
  type SideBoundaryConfig,
  type SpotlightDirective,
  type StencilProperty,
  type TopologyClass,
  type WallSlipMode,
} from '../../contracts';
import { applyScenarioPatch } from '../../state/labStore';
import {
  computeDryWetStats,
  evaluateBathymetry,
  evaluateInitialElevation,
  evaluateInitialVelocity,
} from '../builder/fieldSynthesis';
import { computeStabilityMetrics } from '../builder/physics';
import { SCENARIO_PRESETS, type ScenarioPresetMeta } from '../builder/presets';
import { encodeScenarioToUrlToken } from '../builder/serialization';
import { COLORMAP_NAMES, type ColormapName } from '../telemetry/colormaps';
import { createNextProbe, type TelemetryHistoryBuffer } from '../telemetry/telemetryStore';
import {
  BATHYMETRY_SCULPT_OP_NAMES,
  sculptBathymetryOps,
  type BathymetrySculptOp,
} from './bathymetrySculpt';
import { getOwningTabForDomHandle, listPresentDomHandles } from './domHandles';
import {
  buildFieldCsv,
  buildScenarioJson,
  buildSnapshotJson,
  buildTelemetryCsv,
  triggerBrowserDownload,
} from './exporters';

const FIELD_KEYS = Object.keys(FIELD_ID_MAP) as FieldKey[];
const CORE_TABS = ['builder', 'telemetry', 'stencil', 'lexicon'] as const;
const BOUNDARY_KINDS: BoundaryKind[] = [
  'closed_noslip',
  'closed_freeslip',
  'radiative',
  'flather',
  'neumann',
];
const STENCIL_PROPERTIES: StencilProperty[] = [
  'waterlevel_continuity',
  'momentum_u',
  'momentum_v',
  'tracer',
];
const TOPOLOGY_CLASSES: TopologyClass[] = ['inner', 'closed', 'open', 'dry_wet'];
const WALL_SLIP_MODES: WallSlipMode[] = ['noslip', 'freeslip'];
const OPEN_BC_SCHEMES: OpenBcScheme[] = ['radiative', 'flather', 'neumann', 'radiatetan', 'sponge'];

export interface TelemetryViewState {
  map2dField: FieldKey;
  map3dField: FieldKey;
  colormap2d?: ColormapName;
  colormap3d?: ColormapName;
  showQuivers?: boolean;
  showStreamlines?: boolean;
  showBathyContours?: boolean;
  show3D?: boolean;
}

export interface StencilOpenRequest {
  property: StencilProperty;
  topology?: TopologyClass;
  boundaryMask?: number;
  wallSlip?: WallSlipMode;
  openBcScheme?: OpenBcScheme;
}

export interface RunUntilParams {
  maxSteps: number;
  targetTimeSec?: number;
  stopOnUnstable?: boolean;
  activeFields?: FieldKey[];
}

export interface RunUntilOutcome {
  stepsExecuted: number;
  finalStep: number;
  finalTimeSec: number;
  unstable: boolean;
  stoppedReason: 'max_steps' | 'target_time' | 'unstable' | 'error';
  telemetry: ScalarTelemetry | null;
  initialTelemetry?: ScalarTelemetry | null;
}

/**
 * Dependency-injected control surface connecting `ShelLabAiBridge` to the active app store,
 * worker client, telemetry store, and viewports (or mocks in unit tests).
 */
export interface LabControlAdapter {
  getActiveTab(): string;
  getAvailableTabs?(): string[];
  getEngineBackend(): 'wasm' | 'mock';
  getSimState(): 'idle' | 'running' | 'paused' | 'unstable' | 'error';
  getScenario(): ScenarioConfig;
  getLatestFrame(): FrameEvent | null;
  getLiveWbbTelemetry?(): WbbObcTelemetry | null | Promise<WbbObcTelemetry | null>;
  getTelemetryHistory(): TelemetryHistoryBuffer;
  getBathymetryField?(): Float32Array | number[] | null;
  getProbes(): MooringProbeSpec[];
  getViewState(): TelemetryViewState;
  getBaseUrl?(): string;
  getExtraPresets?(): ScenarioPresetMeta[];

  navigate(tab: string): void;
  setSpotlight?(directive: SpotlightDirective | null): void;
  openLexicon(entryId: string): void;
  openStencil(req: StencilOpenRequest): void;

  setScenario(next: ScenarioConfig): void;

  simInit(scenario?: ScenarioConfig): void | Promise<void>;
  simPlay(opts?: {
    stepsPerFrame?: number;
    targetFps?: number;
    activeFields?: FieldKey[];
  }): void | Promise<void>;
  simPause(): void | Promise<void>;
  simStep(count: number, activeFields?: FieldKey[]): FrameEvent | null | Promise<FrameEvent | null>;
  simReset(): void | Promise<void>;
  simRunUntil?(params: RunUntilParams): Promise<RunUntilOutcome>;

  addProbe(probe: MooringProbeSpec): void;
  removeProbe(probeId: string): boolean;
  setViewState(patch: Partial<TelemetryViewState>): TelemetryViewState;

  downloadFile?(filename: string, content: string, mimeType: string): boolean;
}

export interface CreateShelLabBridgeOptions {
  extensionRegistry?: LabExtensionRegistry;
}

/**
 * Validate an arbitrary runtime value against a subset of JSON Schema (`JsonSchema`).
 * Returns a list of human-readable validation errors (empty when valid).
 */
export function validateValueAgainstSchema(
  value: unknown,
  schema: JsonSchema,
  path = 'args',
): string[] {
  const errors: string[] = [];

  switch (schema.type) {
    case 'object': {
      if (value === null || typeof value !== 'object' || Array.isArray(value)) {
        errors.push(`${path} must be an object`);
        return errors;
      }
      const record = value as Record<string, unknown>;
      if (schema.required) {
        for (const reqKey of schema.required) {
          if (record[reqKey] === undefined) {
            errors.push(`${path}.${reqKey} is required`);
          }
        }
      }
      if (schema.properties) {
        for (const [key, propVal] of Object.entries(record)) {
          if (propVal === undefined) continue;
          const propSchema = schema.properties[key];
          if (!propSchema) {
            if (schema.additionalProperties === false) {
              errors.push(`${path}.${key} is not an allowed property`);
            }
            continue;
          }
          errors.push(...validateValueAgainstSchema(propVal, propSchema, `${path}.${key}`));
        }
      }
      break;
    }

    case 'string': {
      if (typeof value !== 'string') {
        errors.push(`${path} must be a string`);
        return errors;
      }
      if (schema.enum && !schema.enum.includes(value)) {
        errors.push(`${path} must be one of [${schema.enum.join(', ')}]`);
      }
      break;
    }

    case 'number':
    case 'integer': {
      if (typeof value !== 'number' || !Number.isFinite(value)) {
        errors.push(`${path} must be a finite ${schema.type}`);
        return errors;
      }
      if (schema.type === 'integer' && !Number.isInteger(value)) {
        errors.push(`${path} must be an integer`);
      }
      if (schema.enum && !schema.enum.includes(value)) {
        errors.push(`${path} must be one of [${schema.enum.join(', ')}]`);
      }
      if (schema.minimum !== undefined && value < schema.minimum) {
        errors.push(`${path} must be >= ${schema.minimum}`);
      }
      if (schema.maximum !== undefined && value > schema.maximum) {
        errors.push(`${path} must be <= ${schema.maximum}`);
      }
      break;
    }

    case 'boolean': {
      if (typeof value !== 'boolean') {
        errors.push(`${path} must be a boolean`);
      }
      break;
    }

    case 'array': {
      if (!Array.isArray(value)) {
        errors.push(`${path} must be an array`);
        return errors;
      }
      if (schema.items) {
        for (let i = 0; i < value.length; i++) {
          errors.push(...validateValueAgainstSchema(value[i], schema.items, `${path}[${i}]`));
        }
      }
      break;
    }
  }

  return errors;
}

function stripBulkyScenarioArrays(scenario: ScenarioConfig): ScenarioConfig {
  const { customDepth: _cd, ...bathyRest } = scenario.bathymetry;
  const { customEta: _ce, ...elevRest } = scenario.initialElevation;
  const { customTracer: _ct, ...tracerRest } = scenario.tracer;
  return {
    ...scenario,
    bathymetry: { ...bathyRest, params: { ...bathyRest.params } },
    initialElevation: { ...elevRest, params: { ...elevRest.params } },
    tracer: { ...tracerRest, params: { ...tracerRest.params } },
  };
}

function mergeSideDeep(
  prev: SideBoundaryConfig,
  patch?: Partial<SideBoundaryConfig>,
): SideBoundaryConfig {
  if (!patch) return prev;
  return {
    ...prev,
    ...patch,
    sponge: patch.sponge ? { ...prev.sponge, ...patch.sponge } : prev.sponge,
    externalEta: patch.externalEta ? { ...prev.externalEta, ...patch.externalEta } : prev.externalEta,
  };
}

function mergeScenarioDeepPatch(
  prev: ScenarioConfig,
  rawPatch: Record<string, unknown>,
): ScenarioConfig {
  const baseMerged = applyScenarioPatch(prev, rawPatch as Partial<ScenarioConfig>);
  const p = rawPatch as Partial<{
    bathymetry?: Partial<ScenarioConfig['bathymetry']>;
    initialElevation?: Partial<ScenarioConfig['initialElevation']>;
    initialVelocity?: Partial<ScenarioConfig['initialVelocity']>;
    tracer?: Partial<ScenarioConfig['tracer']>;
    boundaryConditions?: Partial<{
      sides?: Partial<Record<'north' | 'south' | 'east' | 'west', Partial<SideBoundaryConfig>>>;
    }>;
  }>;

  return {
    ...baseMerged,
    bathymetry: p.bathymetry
      ? {
          ...baseMerged.bathymetry,
          params: p.bathymetry.params
            ? { ...prev.bathymetry.params, ...p.bathymetry.params }
            : baseMerged.bathymetry.params,
        }
      : baseMerged.bathymetry,
    initialElevation: p.initialElevation
      ? {
          ...baseMerged.initialElevation,
          params: p.initialElevation.params
            ? { ...prev.initialElevation.params, ...p.initialElevation.params }
            : baseMerged.initialElevation.params,
        }
      : baseMerged.initialElevation,
    initialVelocity: p.initialVelocity
      ? {
          ...baseMerged.initialVelocity,
          params: p.initialVelocity.params
            ? { ...prev.initialVelocity.params, ...p.initialVelocity.params }
            : baseMerged.initialVelocity.params,
        }
      : baseMerged.initialVelocity,
    tracer: p.tracer
      ? {
          ...baseMerged.tracer,
          params: p.tracer.params
            ? { ...prev.tracer.params, ...p.tracer.params }
            : baseMerged.tracer.params,
        }
      : baseMerged.tracer,
    boundaryConditions: p.boundaryConditions?.sides
      ? {
          ...baseMerged.boundaryConditions,
          sides: {
            north: mergeSideDeep(prev.boundaryConditions.sides.north, p.boundaryConditions.sides.north),
            south: mergeSideDeep(prev.boundaryConditions.sides.south, p.boundaryConditions.sides.south),
            east: mergeSideDeep(prev.boundaryConditions.sides.east, p.boundaryConditions.sides.east),
            west: mergeSideDeep(prev.boundaryConditions.sides.west, p.boundaryConditions.sides.west),
          },
        }
      : baseMerged.boundaryConditions,
  };
}

function nowMs(): number {
  return typeof performance !== 'undefined' && typeof performance.now === 'function'
    ? performance.now()
    : Date.now();
}

function getFieldBuffer(
  adapter: LabControlAdapter,
  fieldKey: FieldKey,
): { data: ArrayLike<number>; step: number; timeSec: number } | null {
  const frame = adapter.getLatestFrame();
  if (frame?.fields[fieldKey]) {
    return {
      data: frame.fields[fieldKey]!,
      step: frame.step,
      timeSec: frame.time,
    };
  }
  if (fieldKey === 'd') {
    const bathy = adapter.getBathymetryField?.() ?? evaluateBathymetry(adapter.getScenario());
    return {
      data: bathy,
      step: frame?.step ?? 0,
      timeSec: frame?.time ?? 0,
    };
  }
  return null;
}

/**
 * Create a complete `ShelLabAiBridge` (`shel-ai-handles/v1`) bound to a `LabControlAdapter`.
 */
export function createShelLabBridge(
  adapter: LabControlAdapter,
  options?: CreateShelLabBridgeOptions,
): ShelLabAiBridge {
  const handles = new Map<string, AiHandleDefinition>();
  const listeners = new Set<(event: ShelAiEvent) => void>();

  const emit = (event: ShelAiEvent) => {
    for (const fn of listeners) {
      try {
        fn(event);
      } catch {
        // Isolate listener exceptions so bridge execution stays deterministic
      }
    }
  };

  const toDescriptor = (def: AiHandleDefinition): AiHandleDescriptor => ({
    name: def.name,
    category: def.category,
    description: def.description,
    mutatesState: def.mutatesState,
    ...(def.requiresConfirmation !== undefined
      ? { requiresConfirmation: def.requiresConfirmation }
      : {}),
    parameters: def.parameters,
  });

  const listHandles = (): AiHandleDescriptor[] =>
    Array.from(handles.values()).map(toDescriptor);

  const getAllPresets = (): ScenarioPresetMeta[] => {
    const extra = adapter.getExtraPresets?.() ?? [];
    const seen = new Set<string>();
    const out: ScenarioPresetMeta[] = [];
    for (const p of [...SCENARIO_PRESETS, ...extra]) {
      if (!seen.has(p.id)) {
        seen.add(p.id);
        out.push(p);
      }
    }
    return out;
  };

  const getAllowedTabs = (): string[] => {
    const set = new Set<string>(CORE_TABS);
    for (const t of adapter.getAvailableTabs?.() ?? []) set.add(t);
    for (const ext of options?.extensionRegistry?.listWorkspaceTabs() ?? []) set.add(ext.id);
    return Array.from(set);
  };

  const computeLiveStability = (scenario: ScenarioConfig) => {
    const depth = evaluateBathymetry(scenario);
    const eta = evaluateInitialElevation(scenario, depth);
    const metrics = computeStabilityMetrics(scenario, depth, eta);
    return { depth, eta, metrics };
  };

  const doDownload = (filename: string, content: string, mimeType: string): boolean => {
    if (adapter.downloadFile) {
      return adapter.downloadFile(filename, content, mimeType);
    }
    return triggerBrowserDownload(filename, content, mimeType);
  };

  const describe = (): LabSnapshotSummary => {
    const scenario = adapter.getScenario();
    const { metrics } = computeLiveStability(scenario);
    const frame = adapter.getLatestFrame();
    const tel = frame?.telemetry ?? null;

    return {
      schemaVersion: 'shel-ai-handles/v1',
      activeTab: adapter.getActiveTab(),
      engineBackend: adapter.getEngineBackend(),
      simState: adapter.getSimState(),
      scenario: {
        id: scenario.id,
        name: scenario.name,
        nx: scenario.grid.nx,
        ny: scenario.grid.ny,
        dx: scenario.grid.dx,
        dy: scenario.grid.dy,
        dt: scenario.time.dt,
        numSteps: scenario.time.numSteps,
        integrator: scenario.time.integrator,
        coriolisEnabled: scenario.physics.coriolis.enabled,
        wettingDryingEnabled: scenario.wettingDrying.enabled,
        tracerEnabled: scenario.tracer.enabled,
      },
      stability: {
        cfl: metrics.cfl,
        cMaxMs: metrics.cMax,
        suggestedSafeDt: metrics.suggestedSafeDt,
        rossbyRadiusM: metrics.rossbyRadiusM,
        status: metrics.status,
      },
      telemetry: tel
        ? {
            step: tel.step,
            timeSec: tel.time,
            totalEnergy: tel.totalEnergy,
            kineticEnergy: tel.kineticEnergy,
            potentialEnergy: tel.potentialEnergy,
            volume: tel.volume,
            maxEta: Math.max(Math.abs(tel.maxEta), Math.abs(tel.minEta)),
            maxSpeed: tel.maxSpeed,
          }
        : null,
      availableHandles: Array.from(handles.values()).map((def) => ({
        name: def.name,
        category: def.category,
        description: def.description,
        mutatesState: def.mutatesState,
        parameters: def.parameters,
      })),
      domHandles: listPresentDomHandles(),
    };
  };

  const registerHandle = (def: AiHandleDefinition): (() => void) => {
    handles.set(def.name, def);
    return () => {
      if (handles.get(def.name) === def) {
        handles.delete(def.name);
      }
    };
  };

  // =========================================================================
  // 1. Navigation & Guidance Handles (6)
  // =========================================================================

  registerHandle({
    name: 'lab.describe',
    category: 'navigation',
    description:
      'Return a full LabSnapshotSummary (active tab, scenario parameters, live CFL & Rossby stability, latest telemetry, available handles, and mounted DOM handles).',
    mutatesState: false,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: () => ({ ok: true, data: describe() }),
  });

  registerHandle({
    name: 'lab.navigate',
    category: 'navigation',
    description: 'Switch the active SHEL workspace tab (builder, telemetry, stencil, lexicon, or registered extension tab).',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['tab'],
      additionalProperties: false,
      properties: {
        tab: {
          type: 'string',
          description: 'Target workspace tab identifier (e.g. builder, telemetry, stencil, lexicon).',
        },
      },
    },
    execute: (args) => {
      const tab = String(args.tab);
      const allowed = getAllowedTabs();
      if (!allowed.includes(tab)) {
        return {
          ok: false,
          error: `Unknown workspace tab "${tab}". Available tabs: ${allowed.join(', ')}.`,
        };
      }
      adapter.navigate(tab);
      return { ok: true, data: { activeTab: tab } };
    },
  });

  registerHandle({
    name: 'lab.highlightElement',
    category: 'navigation',
    description:
      'Spotlight a UI control by its data-shel-handle ID with a focus ring and educational callout tooltip. Automatically navigates to the owning workspace tab when needed.',
    mutatesState: false,
    parameters: {
      type: 'object',
      required: ['domHandle', 'title', 'message'],
      additionalProperties: false,
      properties: {
        domHandle: { type: 'string', description: 'Canonical data-shel-handle identifier.' },
        title: { type: 'string', description: 'Short callout heading.' },
        message: { type: 'string', description: 'Educational guidance displayed in the callout.' },
        durationMs: { type: 'integer', minimum: 500, maximum: 60000 },
        autoNavigate: {
          type: 'boolean',
          description: 'Navigate to the owning tab automatically if not currently active (default true).',
        },
      },
    },
    execute: (args) => {
      const domHandle = String(args.domHandle);
      const title = String(args.title);
      const message = String(args.message);
      const durationMs = typeof args.durationMs === 'number' ? args.durationMs : undefined;
      const autoNavigate = args.autoNavigate !== false;

      const owningTab = getOwningTabForDomHandle(domHandle);
      let navigatedToTab: string | null = null;
      if (autoNavigate && owningTab && owningTab !== adapter.getActiveTab()) {
        if (getAllowedTabs().includes(owningTab)) {
          adapter.navigate(owningTab);
          navigatedToTab = owningTab;
        }
      }

      const directive: SpotlightDirective = {
        domHandle,
        title,
        message,
        ...(durationMs !== undefined ? { durationMs } : {}),
      };

      return {
        ok: true,
        data: { domHandle, navigatedToTab, activeTab: adapter.getActiveTab() },
        spotlight: directive,
      };
    },
  });

  registerHandle({
    name: 'lab.clearHighlights',
    category: 'navigation',
    description: 'Dismiss any active UI spotlight focus ring and callout.',
    mutatesState: false,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: () => {
      adapter.setSpotlight?.(null);
      emit({ type: 'SPOTLIGHT', directive: null });
      return { ok: true, data: { cleared: true } };
    },
  });

  registerHandle({
    name: 'lab.openLexicon',
    category: 'navigation',
    description: 'Open the contextual KaTeX GFD & Numerical Methods Lexicon drawer on a specific entry ID.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['entryId'],
      additionalProperties: false,
      properties: {
        entryId: { type: 'string', description: 'Lexicon entry slug ID (e.g. cfl-condition, arakawa-c-grid).' },
      },
    },
    execute: (args) => {
      const entryId = String(args.entryId);
      adapter.openLexicon(entryId);
      return { ok: true, data: { entryId } };
    },
  });

  registerHandle({
    name: 'lab.openStencil',
    category: 'navigation',
    description: 'Open the Arakawa C-Grid Stencil Lab pre-selected to an equation, topology, boundary bitmask, and BC scheme.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['property'],
      additionalProperties: false,
      properties: {
        property: { type: 'string', enum: STENCIL_PROPERTIES },
        topology: { type: 'string', enum: TOPOLOGY_CLASSES },
        boundaryMask: { type: 'integer', minimum: 0, maximum: 15 },
        wallSlip: { type: 'string', enum: WALL_SLIP_MODES },
        openBcScheme: { type: 'string', enum: OPEN_BC_SCHEMES },
      },
    },
    execute: (args) => {
      const req: StencilOpenRequest = {
        property: args.property as StencilProperty,
        ...(args.topology !== undefined ? { topology: args.topology as TopologyClass } : {}),
        ...(args.boundaryMask !== undefined ? { boundaryMask: Number(args.boundaryMask) } : {}),
        ...(args.wallSlip !== undefined ? { wallSlip: args.wallSlip as WallSlipMode } : {}),
        ...(args.openBcScheme !== undefined ? { openBcScheme: args.openBcScheme as OpenBcScheme } : {}),
      };
      adapter.openStencil(req);
      return { ok: true, data: req };
    },
  });

  // =========================================================================
  // 2. Scenario Setup, Tuning & Validation Handles (7)
  // =========================================================================

  registerHandle({
    name: 'scenario.listPresets',
    category: 'scenario',
    description: 'List all curated SHEL benchmark, GFD, and coastal presets with grid spacing, dt, CFL, and Rossby radius.',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        category: { type: 'string', enum: ['benchmark', 'gfd', 'coastal'] },
      },
    },
    execute: (args) => {
      const filterCat = typeof args.category === 'string' ? args.category : undefined;
      const presets = getAllPresets()
        .filter((p) => !filterCat || p.category === filterCat)
        .map((p) => {
          const sc = p.create();
          const { metrics } = computeLiveStability(sc);
          return {
            id: p.id,
            code: p.code,
            title: p.title,
            subtitle: p.subtitle,
            description: sc.description,
            category: p.category,
            highlights: p.highlights,
            grid: { nx: sc.grid.nx, ny: sc.grid.ny, dx: sc.grid.dx, dy: sc.grid.dy },
            dt: sc.time.dt,
            numSteps: sc.time.numSteps,
            cfl: metrics.cfl,
            cMaxMs: metrics.cMax,
            suggestedSafeDt: metrics.suggestedSafeDt,
            rossbyRadiusM: metrics.rossbyRadiusM,
            status: metrics.status,
          };
        });
      return { ok: true, data: { count: presets.length, presets } };
    },
  });

  registerHandle({
    name: 'scenario.loadPreset',
    category: 'scenario',
    description: 'Load a curated SHEL scenario preset by ID (or code) and optionally initialize the simulation engine.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['presetId'],
      additionalProperties: false,
      properties: {
        presetId: { type: 'string', description: 'Preset ID (e.g. ic-b-gaussian-wave) or short code (e.g. IC-B).' },
        autoInit: { type: 'boolean', description: 'Initialize the simulation worker immediately after loading.' },
      },
    },
    execute: async (args) => {
      const target = String(args.presetId).trim();
      const presets = getAllPresets();
      const found =
        presets.find((p) => p.id === target) ??
        presets.find((p) => p.code.toLowerCase() === target.toLowerCase());
      if (!found) {
        return {
          ok: false,
          error: `Unknown preset "${target}". Available presets: ${presets.map((p) => p.id).join(', ')}.`,
        };
      }
      const next = found.create();
      adapter.setScenario(next);
      const autoInit = args.autoInit === true;
      if (autoInit) {
        await adapter.simInit(next);
      }
      const { metrics } = computeLiveStability(next);
      return {
        ok: true,
        data: {
          presetId: found.id,
          code: found.code,
          name: next.name,
          initialized: autoInit,
          stability: {
            cfl: metrics.cfl,
            cMaxMs: metrics.cMax,
            suggestedSafeDt: metrics.suggestedSafeDt,
            rossbyRadiusM: metrics.rossbyRadiusM,
            status: metrics.status,
          },
        },
        warnings: metrics.warnings.length > 0 ? metrics.warnings : undefined,
      };
    },
  });

  registerHandle({
    name: 'scenario.get',
    category: 'scenario',
    description: 'Read the active ScenarioConfig v1 (omits bulky customDepth/customEta/customTracer arrays unless includeArrays is true).',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        includeArrays: { type: 'boolean', description: 'Include raw custom 2D arrays when true (default false).' },
      },
    },
    execute: (args) => {
      const current = adapter.getScenario();
      const includeArrays = args.includeArrays === true;
      return {
        ok: true,
        data: includeArrays ? current : stripBulkyScenarioArrays(current),
      };
    },
  });

  registerHandle({
    name: 'scenario.patch',
    category: 'scenario',
    description:
      'Deep-merge a partial ScenarioConfig patch onto the active scenario, immediately recomputing gravity-wave CFL, Rossby radius, and stability warnings.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['patch'],
      additionalProperties: false,
      properties: {
        patch: {
          type: 'object',
          description: 'Partial ScenarioConfig object to merge (e.g. { time: { dt: 10 }, physics: { coriolis: { enabled: false } } }).',
        },
      },
    },
    execute: (args) => {
      const rawPatch = args.patch as Record<string, unknown>;
      const prev = adapter.getScenario();
      const merged = mergeScenarioDeepPatch(prev, rawPatch);

      if (merged.grid.nx < 4 || merged.grid.ny < 4 || !Number.isInteger(merged.grid.nx) || !Number.isInteger(merged.grid.ny)) {
        return { ok: false, error: 'Invalid grid patch: nx and ny must be integers >= 4.' };
      }
      if (merged.grid.dx <= 0 || merged.grid.dy <= 0) {
        return { ok: false, error: 'Invalid grid patch: dx and dy must be strictly positive.' };
      }
      if (!Number.isFinite(merged.time.dt) || merged.time.dt <= 0) {
        return { ok: false, error: 'Invalid time patch: dt must be a finite positive number.' };
      }

      adapter.setScenario(merged);
      const { metrics } = computeLiveStability(merged);

      const warnings = [...metrics.warnings];
      if (
        metrics.cfl > 0.5 &&
        !warnings.some((w) => w.toLowerCase().includes('cfl'))
      ) {
        warnings.push(
          `Gravity-wave CFL (${metrics.cfl.toFixed(3)}) exceeds 0.50. Suggested safe dt: ${metrics.suggestedSafeDt} s.`,
        );
      }

      return {
        ok: true,
        data: {
          scenarioId: merged.id,
          dt: merged.time.dt,
          stability: {
            cfl: metrics.cfl,
            cfl2d: metrics.cfl2d,
            cMaxMs: metrics.cMax,
            suggestedSafeDt: metrics.suggestedSafeDt,
            rossbyRadiusM: metrics.rossbyRadiusM,
            viscNumber: metrics.viscNumber,
            status: metrics.status,
          },
        },
        ...(warnings.length > 0 ? { warnings } : {}),
        ...(metrics.status === 'danger'
          ? {
              spotlight: {
                domHandle: 'builder.cfl-banner',
                title: 'CFL Stability Warning',
                message: `CFL = ${metrics.cfl.toFixed(2)} exceeds stable limit. Reduce dt to <= ${metrics.suggestedSafeDt} s.`,
              },
            }
          : {}),
      };
    },
  });

  registerHandle({
    name: 'scenario.validate',
    category: 'scenario',
    description:
      'Run a pure numerical and physical validation pass checking CFL, grid bounds (8..256), depth positivity / wet-dry consistency, and cell Peclet number.',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        scenario: {
          type: 'object',
          description: 'Optional ScenarioConfig override to validate without mutating active state.',
        },
      },
    },
    execute: (args) => {
      const sc = (args.scenario as ScenarioConfig | undefined) ?? adapter.getScenario();
      const errors: string[] = [];
      const warnings: string[] = [];

      // 1. Grid bounds
      if (sc.grid.nx < 8 || sc.grid.nx > 256 || sc.grid.ny < 8 || sc.grid.ny > 256) {
        errors.push(`Grid dimensions (${sc.grid.nx}x${sc.grid.ny}) must be within [8, 256] along both axes.`);
      }
      if (sc.grid.dx <= 0 || sc.grid.dy <= 0) {
        errors.push(`Grid spacing (dx=${sc.grid.dx}, dy=${sc.grid.dy}) must be strictly positive.`);
      }
      if (sc.time.dt <= 0 || !Number.isFinite(sc.time.dt)) {
        errors.push(`Timestep dt (${sc.time.dt}) must be a positive finite number.`);
      }
      if (sc.time.numSteps < 1) {
        errors.push(`numSteps (${sc.time.numSteps}) must be >= 1.`);
      }

      // 2. Bathymetry, dry/wet consistency, and CFL stability
      const depth = evaluateBathymetry(sc);
      const eta = evaluateInitialElevation(sc, depth);
      const dryWetStats = computeDryWetStats(sc, depth, eta);
      const metrics = computeStabilityMetrics(sc, depth, eta);

      if (dryWetStats.wetCells === 0) {
        errors.push('No wet water cells exist in the domain (wetCells === 0).');
      }
      if (sc.wettingDrying.enabled) {
        if (sc.wettingDrying.hDry <= sc.wettingDrying.hMin) {
          errors.push(
            `Wetting-drying threshold hDry (${sc.wettingDrying.hDry}) must exceed hMin (${sc.wettingDrying.hMin}).`,
          );
        }
      } else if (dryWetStats.wetCells > 0 && dryWetStats.minH <= 0) {
        warnings.push(
          `Negative total water depth (minH=${dryWetStats.minH.toFixed(3)} m) with wetting-drying disabled. Enable wettingDrying or deepen bathymetry.`,
        );
      }

      for (const w of metrics.warnings) {
        warnings.push(w);
      }
      if (metrics.status === 'danger') {
        errors.push(
          `Numerical stability limit exceeded (CFL=${metrics.cfl.toFixed(3)}, suggested safe dt=${metrics.suggestedSafeDt} s).`,
        );
      }

      // 3. Cell Peclet number Pe_num = U * dx / nu
      const { u, v } = evaluateInitialVelocity(sc, eta, depth);
      let maxInitSpeed = 0;
      for (let k = 0; k < u.length; k++) {
        const spd = Math.hypot(u[k], v[k]);
        if (spd > maxInitSpeed) maxInitSpeed = spd;
      }
      const frameSpeed = adapter.getLatestFrame()?.telemetry.maxSpeed ?? 0;
      const charVelocity = Math.max(maxInitSpeed, frameSpeed, 0.02 * metrics.cMax);
      const minGrid = Math.max(1e-6, Math.min(sc.grid.dx, sc.grid.dy));
      const pecletNumber =
        sc.physics.viscosity.enabled && sc.physics.viscosity.nu > 0
          ? (charVelocity * minGrid) / sc.physics.viscosity.nu
          : null;

      if (
        sc.physics.advection.enabled &&
        sc.physics.advection.scheme === 'centered_flux_matlab' &&
        (pecletNumber === null || pecletNumber > 2)
      ) {
        warnings.push(
          pecletNumber === null
            ? 'Centered advection is active with zero horizontal viscosity (Pe_num = infinity); dispersive grid-scale ripples may occur.'
            : `Cell Peclet number Pe_num = ${pecletNumber.toFixed(2)} > 2 for centered advection; consider increasing viscosity nu or switching to upwind_first.`,
        );
      }

      return {
        ok: true,
        data: {
          valid: errors.length === 0,
          errors,
          warnings,
          pecletNumber,
          dryWetStats,
          stability: {
            cfl: metrics.cfl,
            cfl2d: metrics.cfl2d,
            cMaxMs: metrics.cMax,
            suggestedSafeDt: metrics.suggestedSafeDt,
            rossbyRadiusM: metrics.rossbyRadiusM,
            viscNumber: metrics.viscNumber,
            status: metrics.status,
          },
        },
        ...(warnings.length > 0 ? { warnings } : {}),
      };
    },
  });

  registerHandle({
    name: 'scenario.sculptBathymetry',
    category: 'scenario',
    description:
      'Programmatically sculpt the 2D seabed depth field using ordered operations (flatten, seamount, trench, sloping_beach, island_circle, land_rect, channel_strait).',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['ops'],
      additionalProperties: false,
      properties: {
        ops: {
          type: 'array',
          description: 'Ordered sequence of bathymetry sculpting operations.',
          items: {
            type: 'object',
            required: ['op'],
            properties: {
              op: { type: 'string', enum: [...BATHYMETRY_SCULPT_OP_NAMES] },
            },
          },
        },
      },
    },
    execute: (args) => {
      const ops = args.ops as BathymetrySculptOp[];
      if (ops.length === 0) {
        return { ok: false, error: 'ops array must contain at least one sculpting operation.' };
      }
      const current = adapter.getScenario();
      const sculpted = sculptBathymetryOps(current, ops);
      adapter.setScenario(sculpted.scenario);

      const { metrics } = computeLiveStability(sculpted.scenario);
      return {
        ok: true,
        data: {
          opsApplied: sculpted.opsApplied,
          nx: sculpted.scenario.grid.nx,
          ny: sculpted.scenario.grid.ny,
          length: sculpted.depth.length,
          stats: sculpted.stats,
          stability: {
            cfl: metrics.cfl,
            cMaxMs: metrics.cMax,
            suggestedSafeDt: metrics.suggestedSafeDt,
            status: metrics.status,
          },
        },
        ...(metrics.warnings.length > 0 ? { warnings: metrics.warnings } : {}),
      };
    },
  });

  registerHandle({
    name: 'scenario.diagnoseWbbObc',
    category: 'scenario',
    description:
      'Run the Track 5 Extended WBB (Weiss-Bourguignon-Brezis) OBC prognostic & diagnostic analyzer for 2D barotropic, 2.5D two-layer, or 3D baroclinic non-planetary scenarios. Evaluates non-flat topographic steepness alpha_topo, dry/wet open-edge fraction, CFL_OBC, rotation number Lambda_f, sponge optical depth tau_sponge, virtual-wall reflection risk, and optimal impedance-matched sponge gamma*.',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {},
    },
    execute: async () => {
      const scenario = adapter.getScenario();
      const liveWbb = adapter.getLiveWbbTelemetry ? await adapter.getLiveWbbTelemetry() : null;
      const report = analyzeScenarioWbbPrognostic(scenario, liveWbb ?? null);
      return {
        ok: true,
        handle: 'scenario.diagnoseWbbObc',
        data: report,
        ...(report.virtualWallWarning
          ? {
              warnings: [
                `Virtual-wall sponge reflection risk (tau_sponge=${report.currentOpticalDepth.toFixed(2)}): consider applying gamma*=${report.recommendedSpongeGamma.toFixed(4)} via scenario.applyWbbObcRecommendation.`,
              ],
            }
          : {}),
      };
    },
  });

  registerHandle({
    name: 'scenario.applyWbbObcRecommendation',
    category: 'scenario',
    description:
      'Apply the Track 5 Extended WBB OBC recommendation (Flather/radiative kind, tangential radiation, sponge width W, and optimal impedance-matched gamma* adjusted for non-flat alpha_topo and dry/wet masks) to open sides or specified sides of the active scenario.',
    mutatesState: true,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        sides: {
          type: 'array',
          description: 'Optional list of boundary sides to tune (defaults to all currently open sides).',
          items: { type: 'string', enum: ['north', 'south', 'east', 'west'] },
        },
        overrideGamma: {
          type: 'number',
          description: 'Optional explicit sponge gamma override in [0.0005, 0.2].',
        },
        overrideWidthCells: {
          type: 'number',
          description: 'Optional explicit sponge width in cells [2..20].',
        },
      },
    },
    execute: (args) => {
      const scenario = adapter.getScenario();
      const report = analyzeScenarioWbbPrognostic(scenario, null);
      if (!report.supported) {
        return {
          ok: false,
          handle: 'scenario.applyWbbObcRecommendation',
          error: report.summary,
        };
      }
      const targetSides = Array.isArray(args.sides)
        ? (args.sides.filter(
            (s): s is ObcSideKey => s === 'north' || s === 'south' || s === 'east' || s === 'west',
          ) as ObcSideKey[])
        : undefined;
      const tunedReport = {
        ...report,
        recommendedSpongeGamma:
          typeof args.overrideGamma === 'number' && Number.isFinite(args.overrideGamma)
            ? Math.max(0.0005, Math.min(0.2, args.overrideGamma))
            : report.recommendedSpongeGamma,
        recommendedSpongeWidth:
          typeof args.overrideWidthCells === 'number' && Number.isFinite(args.overrideWidthCells)
            ? Math.max(2, Math.min(20, Math.round(args.overrideWidthCells)))
            : report.recommendedSpongeWidth,
      };
      const nextBc = buildWbbObcPatch(scenario, tunedReport, targetSides);
      adapter.setScenario({
        ...scenario,
        boundaryConditions: nextBc,
      });
      const after = analyzeScenarioWbbPrognostic(adapter.getScenario(), null);
      return {
        ok: true,
        handle: 'scenario.applyWbbObcRecommendation',
        data: {
          appliedSides: targetSides ?? report.openSides,
          recommendedObcKind: tunedReport.recommendedObcKind,
          recommendedTangentialRad: tunedReport.recommendedTangentialRad,
          spongeWidthCells: tunedReport.recommendedSpongeWidth,
          spongeGamma: tunedReport.recommendedSpongeGamma,
          postTuneOpticalDepth: after.currentOpticalDepth,
          summary: after.summary,
        },
      };
    },
  });

  registerHandle({
    name: 'scenario.setBoundary',
    category: 'scenario',
    description:
      'Configure north, south, east, west, or all domain boundaries: BC kind, tangential radiation, active Flather tidal forcing, and cosine sponge layer.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['side'],
      additionalProperties: false,
      properties: {
        side: { type: 'string', enum: ['north', 'south', 'east', 'west', 'all'] },
        kind: { type: 'string', enum: BOUNDARY_KINDS },
        tangentialRadiation: { type: 'boolean' },
        openBoundaryNumerics: { type: 'string', enum: ['matlab', 'legacy'] },
        noslipWalls: { type: 'boolean' },
        sponge: {
          type: 'object',
          additionalProperties: false,
          properties: {
            enabled: { type: 'boolean' },
            widthCells: { type: 'integer', minimum: 1, maximum: 64 },
            gamma: { type: 'number', minimum: 0, maximum: 1 },
          },
        },
        externalEta: {
          type: 'object',
          additionalProperties: false,
          properties: {
            enabled: { type: 'boolean' },
            amplitude: { type: 'number', minimum: 0, maximum: 50 },
            periodSec: { type: 'number', minimum: 1 },
            phaseRad: { type: 'number' },
          },
        },
      },
    },
    execute: (args) => {
      const sideArg = args.side as 'north' | 'south' | 'east' | 'west' | 'all';
      const targetSides: Array<'north' | 'south' | 'east' | 'west'> =
        sideArg === 'all' ? ['north', 'south', 'east', 'west'] : [sideArg];

      const prev = adapter.getScenario();
      const nextSides = { ...prev.boundaryConditions.sides };

      for (const s of targetSides) {
        const cur = nextSides[s];
        const kind = (args.kind as BoundaryKind | undefined) ?? cur.kind;
        const spongePatch = args.sponge as Partial<SideBoundaryConfig['sponge']> | undefined;
        const extPatch = args.externalEta as Partial<SideBoundaryConfig['externalEta']> | undefined;
        nextSides[s] = {
          kind,
          tangentialRadiation:
            typeof args.tangentialRadiation === 'boolean'
              ? args.tangentialRadiation
              : cur.tangentialRadiation,
          sponge: spongePatch ? { ...cur.sponge, ...spongePatch } : cur.sponge,
          externalEta: extPatch ? { ...cur.externalEta, ...extPatch } : cur.externalEta,
        };
      }

      const next: ScenarioConfig = {
        ...prev,
        boundaryConditions: {
          ...prev.boundaryConditions,
          ...(args.openBoundaryNumerics !== undefined
            ? { openBoundaryNumerics: args.openBoundaryNumerics as 'matlab' | 'legacy' }
            : {}),
          ...(typeof args.noslipWalls === 'boolean' ? { noslipWalls: args.noslipWalls } : {}),
          sides: nextSides,
        },
      };

      adapter.setScenario(next);
      return {
        ok: true,
        data: {
          updatedSides: targetSides,
          boundaryConditions: next.boundaryConditions,
        },
      };
    },
  });

  registerHandle({
    name: 'scenario.setRigidLid3d',
    category: 'scenario',
    description:
      'Toggle 3D baroclinic rigid-lid mode ON (barotropicCoupling = false, 2D divergence-free transport projection for rotating-tank vortices) or OFF (barotropicCoupling = true, coupled free-surface elevation).',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['enabled'],
      additionalProperties: false,
      properties: {
        enabled: {
          type: 'boolean',
          description: 'true = Rigid Lid ON (barotropicCoupling: false); false = Free Surface coupled (barotropicCoupling: true).',
        },
        enableStage2IfNeeded: {
          type: 'boolean',
          description: 'Optional: if true, initializes a default Stage 2 3D config when the current scenario is 2D.',
        },
      },
    },
    execute: (args) => {
      const enabled = Boolean(args.enabled);
      const enableStage2IfNeeded = Boolean(args.enableStage2IfNeeded);
      const prev = adapter.getScenario();

      if (!prev.stage2?.enabled && !enableStage2IfNeeded) {
        return {
          ok: false,
          error:
            'Current scenario does not have 3D Stage 2 enabled. Load a 3D baroclinic preset first or pass enableStage2IfNeeded: true.',
        };
      }

      const prevStage2 = prev.stage2 ?? {
        enabled: true,
        precisionMode: 'strict_f64' as const,
        verticalGrid: { kind: 'sigma' as const, nz: 20, domainDepthM: 20 },
        verticalMixing: { scheme: 'constant' as const, nuV0: 0, nuVMax: 0, kvBg: 0, implicitThomasVertical: true },
        barotropicCoupling: !enabled,
      };

      const next: ScenarioConfig = {
        ...prev,
        stage2: {
          ...prevStage2,
          enabled: true,
          barotropicCoupling: !enabled,
        },
      };

      adapter.setScenario(next);
      return {
        ok: true,
        data: {
          rigidLid: enabled,
          barotropicCoupling: !enabled,
          mode: enabled ? 'rigid_lid' : 'free_surface',
        },
      };
    },
  });

  // =========================================================================
  // 3. Simulation Execution Handles (6)
  // =========================================================================

  registerHandle({
    name: 'sim.init',
    category: 'simulation',
    description: 'Initialize the simulation worker with the active ScenarioConfig.',
    mutatesState: true,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: async () => {
      const scenario = adapter.getScenario();
      await adapter.simInit(scenario);
      return {
        ok: true,
        data: {
          scenarioId: scenario.id,
          simState: adapter.getSimState(),
        },
      };
    },
  });

  registerHandle({
    name: 'sim.play',
    category: 'simulation',
    description: 'Start continuous simulation playback in the Live Lab worker.',
    mutatesState: true,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        stepsPerFrame: { type: 'integer', minimum: 1, maximum: 500 },
        targetFps: { type: 'integer', minimum: 1, maximum: 120 },
        activeFields: { type: 'array', items: { type: 'string', enum: FIELD_KEYS } },
      },
    },
    execute: async (args) => {
      await adapter.simPlay({
        ...(typeof args.stepsPerFrame === 'number' ? { stepsPerFrame: args.stepsPerFrame } : {}),
        ...(typeof args.targetFps === 'number' ? { targetFps: args.targetFps } : {}),
        ...(Array.isArray(args.activeFields) ? { activeFields: args.activeFields as FieldKey[] } : {}),
      });
      return { ok: true, data: { simState: adapter.getSimState() } };
    },
  });

  registerHandle({
    name: 'sim.pause',
    category: 'simulation',
    description: 'Pause the running simulation worker.',
    mutatesState: true,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: async () => {
      await adapter.simPause();
      return { ok: true, data: { simState: adapter.getSimState() } };
    },
  });

  registerHandle({
    name: 'sim.step',
    category: 'simulation',
    description: 'Advance the simulation deterministically by a fixed number of timesteps.',
    mutatesState: true,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        count: { type: 'integer', minimum: 1, maximum: 5000 },
        activeFields: { type: 'array', items: { type: 'string', enum: FIELD_KEYS } },
      },
    },
    execute: async (args) => {
      const count = typeof args.count === 'number' ? args.count : 1;
      const activeFields = Array.isArray(args.activeFields)
        ? (args.activeFields as FieldKey[])
        : undefined;
      const frame = await adapter.simStep(count, activeFields);
      return {
        ok: true,
        data: {
          stepsRequested: count,
          step: frame?.step ?? null,
          timeSec: frame?.time ?? null,
          cfl: frame?.cfl ?? null,
          unstable: frame?.unstable ?? false,
          telemetry: frame?.telemetry ?? null,
        },
      };
    },
  });

  registerHandle({
    name: 'sim.runUntil',
    category: 'simulation',
    description:
      'Deterministically step the simulation in batches until maxSteps, targetTimeSec, or instability is reached, returning final telemetry and conservation deltas.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['maxSteps'],
      additionalProperties: false,
      properties: {
        maxSteps: { type: 'integer', minimum: 1, maximum: 100000 },
        targetTimeSec: { type: 'number', minimum: 0 },
        stopOnUnstable: { type: 'boolean' },
        activeFields: { type: 'array', items: { type: 'string', enum: FIELD_KEYS } },
      },
    },
    execute: async (args) => {
      const maxSteps = Number(args.maxSteps);
      const targetTimeSec = typeof args.targetTimeSec === 'number' ? args.targetTimeSec : undefined;
      const stopOnUnstable = args.stopOnUnstable !== false;
      const activeFields = Array.isArray(args.activeFields)
        ? (args.activeFields as FieldKey[])
        : undefined;

      const beforeTelemetry = adapter.getLatestFrame()?.telemetry ?? null;
      let outcome: RunUntilOutcome;

      if (adapter.simRunUntil) {
        outcome = await adapter.simRunUntil({
          maxSteps,
          targetTimeSec,
          stopOnUnstable,
          activeFields,
        });
      } else {
        // Deterministic batched fallback built on adapter.simStep
        const dt = Math.max(1e-9, adapter.getScenario().time.dt);
        let executed = 0;
        let lastFrame: FrameEvent | null = adapter.getLatestFrame();
        let stoppedReason: RunUntilOutcome['stoppedReason'] = 'max_steps';

        while (executed < maxSteps) {
          const currentTime = lastFrame?.time ?? 0;
          if (targetTimeSec !== undefined && currentTime >= targetTimeSec) {
            stoppedReason = 'target_time';
            break;
          }
          let batch = Math.min(10, maxSteps - executed);
          if (targetTimeSec !== undefined) {
            const stepsToTarget = Math.max(1, Math.ceil((targetTimeSec - currentTime) / dt));
            batch = Math.min(batch, stepsToTarget);
          }
          const frame = await adapter.simStep(batch, activeFields);
          executed += batch;
          if (!frame) {
            stoppedReason = 'error';
            break;
          }
          lastFrame = frame;
          if (stopOnUnstable && frame.unstable) {
            stoppedReason = 'unstable';
            break;
          }
          if (targetTimeSec !== undefined && frame.time >= targetTimeSec) {
            stoppedReason = 'target_time';
            break;
          }
        }

        outcome = {
          stepsExecuted: executed,
          finalStep: lastFrame?.step ?? 0,
          finalTimeSec: lastFrame?.time ?? 0,
          unstable: lastFrame?.unstable ?? false,
          stoppedReason,
          telemetry: lastFrame?.telemetry ?? null,
          initialTelemetry: beforeTelemetry,
        };
      }

      const initTel = outcome.initialTelemetry ?? beforeTelemetry;
      const finalTel = outcome.telemetry;
      const e0 = initTel?.totalEnergy ?? 0;
      const eFinal = finalTel?.totalEnergy ?? 0;
      const deltaTotalEnergyRel = Math.abs(e0) > 1e-12 ? (eFinal - e0) / Math.abs(e0) : 0;
      const deltaVolume = (finalTel?.volume ?? 0) - (initTel?.volume ?? 0);
      const maxAbsEta = finalTel
        ? Math.max(Math.abs(finalTel.maxEta), Math.abs(finalTel.minEta))
        : 0;
      const maxSpeed = finalTel?.maxSpeed ?? 0;

      return {
        ok: true,
        data: {
          stepsExecuted: outcome.stepsExecuted,
          finalStep: outcome.finalStep,
          finalTimeSec: outcome.finalTimeSec,
          stoppedReason: outcome.stoppedReason,
          unstable: outcome.unstable,
          telemetry: finalTel,
          delta: {
            deltaTotalEnergyRel,
            deltaVolume,
            maxAbsEta,
            maxSpeed,
          },
        },
        ...(outcome.unstable
          ? {
              warnings: [
                `Simulation became unstable at step ${outcome.finalStep} (t = ${outcome.finalTimeSec} s).`,
              ],
            }
          : {}),
      };
    },
  });

  registerHandle({
    name: 'sim.reset',
    category: 'simulation',
    description: 'Reset the simulation worker back to step 0 with the current ScenarioConfig.',
    mutatesState: true,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: async () => {
      await adapter.simReset();
      return { ok: true, data: { simState: adapter.getSimState() } };
    },
  });

  // =========================================================================
  // 4. Telemetry, Probing & Viewports Handles (6)
  // =========================================================================

  registerHandle({
    name: 'telemetry.getSummary',
    category: 'telemetry',
    description: 'Return the latest scalar telemetry snapshot plus energy and volume drift since t=0.',
    mutatesState: false,
    parameters: { type: 'object', properties: {}, additionalProperties: false },
    execute: () => {
      const frame = adapter.getLatestFrame();
      const history = adapter.getTelemetryHistory();
      const tel = frame?.telemetry ?? null;
      const n = history.length;
      const e0 = n > 0 ? history.totalEnergy[0] : tel?.totalEnergy ?? 0;
      const vol0 = n > 0 ? history.volume[0] : tel?.volume ?? 0;
      const relEnergyDriftPct =
        tel && Math.abs(e0) > 1e-12 ? ((tel.totalEnergy - e0) / Math.abs(e0)) * 100 : 0;
      const volumeDriftM3 = tel ? tel.volume - vol0 : 0;

      return {
        ok: true,
        data: {
          simState: adapter.getSimState(),
          historyPoints: n,
          probeCount: adapter.getProbes().length,
          telemetry: tel,
          drift: {
            relativeEnergyDriftPct: relEnergyDriftPct,
            volumeDriftM3,
          },
        },
      };
    },
  });

  registerHandle({
    name: 'telemetry.getFieldStats',
    category: 'telemetry',
    description:
      'Compute min, max, mean, RMS, L2 norm, wet-cell count, and (ix, iy) extrema coordinates for any of the 14 physical fields.',
    mutatesState: false,
    parameters: {
      type: 'object',
      required: ['fieldKey'],
      additionalProperties: false,
      properties: {
        fieldKey: { type: 'string', enum: FIELD_KEYS },
      },
    },
    execute: (args) => {
      const fieldKey = args.fieldKey as FieldKey;
      const scenario = adapter.getScenario();
      const { nx, ny } = scenario.grid;
      const resolved = getFieldBuffer(adapter, fieldKey);
      if (!resolved) {
        return {
          ok: false,
          error: `Field "${fieldKey}" is not available in the latest simulation frame. Ensure the simulation is initialized and the field is active.`,
        };
      }

      const { data, step, timeSec } = resolved;
      const frame = adapter.getLatestFrame();
      const wetMask = frame?.fields.wet_mask;
      const totalCells = nx * ny;
      const len = Math.min(totalCells, data.length);

      let min = Infinity;
      let max = -Infinity;
      let minIdx = 0;
      let maxIdx = 0;
      let sum = 0;
      let sumSq = 0;
      let wetCellCount = 0;

      for (let k = 0; k < len; k++) {
        const val = data[k];
        if (!Number.isFinite(val)) continue;
        const isWet =
          fieldKey === 'd' || fieldKey === 'wet_mask'
            ? true
            : wetMask
              ? wetMask[k] >= 0.5
              : true;
        if (!isWet) continue;

        wetCellCount++;
        sum += val;
        sumSq += val * val;
        if (val < min) {
          min = val;
          minIdx = k;
        }
        if (val > max) {
          max = val;
          maxIdx = k;
        }
      }

      if (wetCellCount === 0) {
        return {
          ok: true,
          data: {
            fieldKey,
            step,
            timeSec,
            min: 0,
            max: 0,
            mean: 0,
            rms: 0,
            l2: 0,
            wetCellCount: 0,
            totalCells,
            minLoc: { ix: 0, iy: 0 },
            maxLoc: { ix: 0, iy: 0 },
          },
        };
      }

      const mean = sum / wetCellCount;
      const rms = Math.sqrt(sumSq / wetCellCount);
      const l2 = Math.sqrt(sumSq);

      return {
        ok: true,
        data: {
          fieldKey,
          step,
          timeSec,
          min,
          max,
          mean,
          rms,
          l2,
          wetCellCount,
          totalCells,
          minLoc: { ix: minIdx % nx, iy: Math.floor(minIdx / nx) },
          maxLoc: { ix: maxIdx % nx, iy: Math.floor(maxIdx / nx) },
        },
      };
    },
  });

  registerHandle({
    name: 'telemetry.sampleTransect',
    category: 'telemetry',
    description:
      'Sample a 1D cross-section transect along grid axis x (row iy=index) or y (column ix=index), returning coordM, eta, depth, and speed arrays.',
    mutatesState: false,
    parameters: {
      type: 'object',
      required: ['axis', 'index'],
      additionalProperties: false,
      properties: {
        axis: { type: 'string', enum: ['x', 'y'] },
        index: { type: 'integer', minimum: 0 },
      },
    },
    execute: (args) => {
      const axis = args.axis as 'x' | 'y';
      const index = Number(args.index);
      const scenario = adapter.getScenario();
      const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
      const maxIndex = axis === 'x' ? ny - 1 : nx - 1;
      if (index < 0 || index > maxIndex) {
        return {
          ok: false,
          error: `Transect index ${index} out of bounds for axis "${axis}" (valid range: 0..${maxIndex}).`,
        };
      }

      const frame = adapter.getLatestFrame();
      const bathy = frame?.fields.d ?? adapter.getBathymetryField?.() ?? evaluateBathymetry(scenario);
      const etaField = frame?.fields.eta ?? null;
      const speedField = frame?.fields.speed ?? null;
      const wetField = frame?.fields.wet_mask ?? null;

      const count = axis === 'x' ? nx : ny;
      const coordM = new Array<number>(count);
      const eta = new Array<number>(count);
      const depth = new Array<number>(count);
      const speed = new Array<number>(count);
      const wet = new Array<boolean>(count);

      for (let k = 0; k < count; k++) {
        const i = axis === 'x' ? k : index;
        const j = axis === 'x' ? index : k;
        const idx = j * nx + i;
        coordM[k] = axis === 'x' ? xOrigin + (i + 0.5) * dx : yOrigin + (j + 0.5) * dy;
        const dVal = bathy[idx] ?? 0;
        depth[k] = dVal;
        const isWet = wetField ? wetField[idx] >= 0.5 : dVal > 0;
        wet[k] = isWet;
        eta[k] = etaField && isWet ? etaField[idx] : 0;
        speed[k] = speedField && isWet ? speedField[idx] : 0;
      }

      return {
        ok: true,
        data: {
          axis,
          index,
          step: frame?.step ?? 0,
          timeSec: frame?.time ?? 0,
          coordM,
          eta,
          depth,
          speed,
          wet,
        },
      };
    },
  });

  registerHandle({
    name: 'telemetry.addProbe',
    category: 'telemetry',
    description: 'Add a virtual mooring probe (tide gauge / current meter) at grid coordinates (ix, iy).',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['ix', 'iy'],
      additionalProperties: false,
      properties: {
        ix: { type: 'integer', minimum: 0 },
        iy: { type: 'integer', minimum: 0 },
        label: { type: 'string' },
        color: { type: 'string' },
      },
    },
    execute: (args) => {
      const ix = Number(args.ix);
      const iy = Number(args.iy);
      const { nx, ny } = adapter.getScenario().grid;
      if (ix < 0 || ix >= nx || iy < 0 || iy >= ny) {
        return {
          ok: false,
          error: `Probe coordinates (${ix}, ${iy}) out of bounds for grid ${nx}x${ny}.`,
        };
      }
      const base = createNextProbe(adapter.getProbes(), ix, iy);
      const probe: MooringProbeSpec = {
        ...base,
        ...(typeof args.label === 'string' && args.label.trim() ? { label: args.label.trim() } : {}),
        ...(typeof args.color === 'string' && args.color.trim() ? { color: args.color.trim() } : {}),
      };
      adapter.addProbe(probe);
      const latestFrame = adapter.getLatestFrame();
      return {
        ok: true,
        data: {
          probe,
          latestReading: latestFrame?.probeSamples[probe.id] ?? null,
          totalProbes: adapter.getProbes().length,
        },
      };
    },
  });

  registerHandle({
    name: 'telemetry.removeProbe',
    category: 'telemetry',
    description: 'Remove an existing virtual mooring probe by its probeId.',
    mutatesState: true,
    parameters: {
      type: 'object',
      required: ['probeId'],
      additionalProperties: false,
      properties: {
        probeId: { type: 'string' },
      },
    },
    execute: (args) => {
      const probeId = String(args.probeId);
      const removed = adapter.removeProbe(probeId);
      if (!removed) {
        return { ok: false, error: `Mooring probe "${probeId}" was not found.` };
      }
      return {
        ok: true,
        data: { removedId: probeId, remainingProbes: adapter.getProbes().length },
      };
    },
  });

  registerHandle({
    name: 'telemetry.setView',
    category: 'telemetry',
    description:
      'Configure Live Lab 2D and 3D viewports independently: active fields, colormaps, velocity quivers, streamlines, bathymetry contours, and 3D visibility.',
    mutatesState: true,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        map2dField: { type: 'string', enum: FIELD_KEYS },
        map3dField: { type: 'string', enum: FIELD_KEYS },
        colormap2d: { type: 'string', enum: [...COLORMAP_NAMES] },
        colormap3d: { type: 'string', enum: [...COLORMAP_NAMES] },
        showQuivers: { type: 'boolean' },
        showStreamlines: { type: 'boolean' },
        showBathyContours: { type: 'boolean' },
        show3D: { type: 'boolean' },
      },
    },
    execute: (args) => {
      const patch: Partial<TelemetryViewState> = {};
      if (args.map2dField !== undefined) patch.map2dField = args.map2dField as FieldKey;
      if (args.map3dField !== undefined) patch.map3dField = args.map3dField as FieldKey;
      if (args.colormap2d !== undefined) patch.colormap2d = args.colormap2d as ColormapName;
      if (args.colormap3d !== undefined) patch.colormap3d = args.colormap3d as ColormapName;
      if (typeof args.showQuivers === 'boolean') patch.showQuivers = args.showQuivers;
      if (typeof args.showStreamlines === 'boolean') patch.showStreamlines = args.showStreamlines;
      if (typeof args.showBathyContours === 'boolean') {
        patch.showBathyContours = args.showBathyContours;
      }
      if (typeof args.show3D === 'boolean') patch.show3D = args.show3D;

      const view = adapter.setViewState(patch);
      return { ok: true, data: { view } };
    },
  });

  // =========================================================================
  // 5. Input & Output Data Exporters (5)
  // =========================================================================

  registerHandle({
    name: 'data.exportScenarioJson',
    category: 'export',
    description: 'Export the active ScenarioConfig v1 as a formatted JSON input archive (optionally triggering a browser download).',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        download: { type: 'boolean' },
        filename: { type: 'string' },
        pretty: { type: 'boolean' },
      },
    },
    execute: (args) => {
      const scenario = adapter.getScenario();
      const pretty = args.pretty !== false;
      const content = buildScenarioJson(scenario, pretty);
      const filename =
        typeof args.filename === 'string' && args.filename.trim()
          ? args.filename.trim()
          : `${scenario.id}.scenario.json`;
      const mimeType = 'application/json;charset=utf-8';
      const downloaded = args.download === true ? doDownload(filename, content, mimeType) : false;
      return {
        ok: true,
        data: { filename, mimeType, bytes: content.length, downloaded, content },
      };
    },
  });

  registerHandle({
    name: 'data.exportShareUrl',
    category: 'export',
    description: 'Encode the active ScenarioConfig into a reproducible #scenario=<base64url> shareable URL.',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        includeLargeArrays: { type: 'boolean' },
      },
    },
    execute: (args) => {
      const scenario = adapter.getScenario();
      const { token, strippedCustomArrays } = encodeScenarioToUrlToken(
        scenario,
        args.includeLargeArrays === true,
      );
      const hash = `#scenario=${token}`;
      const baseUrl =
        adapter.getBaseUrl?.() ??
        (typeof window !== 'undefined'
          ? `${window.location.origin}${window.location.pathname}${window.location.search}`
          : '');
      const url = baseUrl ? `${baseUrl}${hash}` : hash;
      return {
        ok: true,
        data: { url, hash, token, strippedCustomArrays },
      };
    },
  });

  registerHandle({
    name: 'data.exportTelemetryCsv',
    category: 'export',
    description:
      'Export the scalar telemetry time series as RFC-4180 CSV (step, time_s, TE_J, KE_J, PE_J, volume_m3, enstrophy, okubo_weiss, max_eta_m, max_speed_ms, cfl, wet_fraction, tracer_mass).',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        download: { type: 'boolean' },
        filename: { type: 'string' },
      },
    },
    execute: (args) => {
      const scenario = adapter.getScenario();
      const history = adapter.getTelemetryHistory();
      const content = buildTelemetryCsv(history);
      const filename =
        typeof args.filename === 'string' && args.filename.trim()
          ? args.filename.trim()
          : `${scenario.id}-telemetry.csv`;
      const mimeType = 'text/csv;charset=utf-8';
      const downloaded = args.download === true ? doDownload(filename, content, mimeType) : false;
      return {
        ok: true,
        data: {
          filename,
          mimeType,
          rowCount: history.length,
          bytes: content.length,
          downloaded,
          content,
        },
      };
    },
  });

  registerHandle({
    name: 'data.exportFieldCsv',
    category: 'export',
    description:
      'Export a 2D (ny x nx) row-major physical field grid as RFC-4180 CSV with metadata comment header (# field, step, time_s, dx, dy, nx, ny).',
    mutatesState: false,
    parameters: {
      type: 'object',
      required: ['fieldKey'],
      additionalProperties: false,
      properties: {
        fieldKey: { type: 'string', enum: FIELD_KEYS },
        download: { type: 'boolean' },
        filename: { type: 'string' },
        precision: { type: 'integer', minimum: 0, maximum: 15 },
      },
    },
    execute: (args) => {
      const fieldKey = args.fieldKey as FieldKey;
      const scenario = adapter.getScenario();
      const resolved = getFieldBuffer(adapter, fieldKey);
      if (!resolved) {
        return {
          ok: false,
          error: `Field "${fieldKey}" is not available in the latest simulation frame.`,
        };
      }
      const { data, step, timeSec } = resolved;
      const content = buildFieldCsv({
        fieldKey,
        data,
        nx: scenario.grid.nx,
        ny: scenario.grid.ny,
        dx: scenario.grid.dx,
        dy: scenario.grid.dy,
        step,
        timeSec,
        precision: typeof args.precision === 'number' ? args.precision : undefined,
      });
      const filename =
        typeof args.filename === 'string' && args.filename.trim()
          ? args.filename.trim()
          : `${scenario.id}-${fieldKey}-step${step}.csv`;
      const mimeType = 'text/csv;charset=utf-8';
      const downloaded = args.download === true ? doDownload(filename, content, mimeType) : false;
      return {
        ok: true,
        data: {
          fieldKey,
          step,
          timeSec,
          nx: scenario.grid.nx,
          ny: scenario.grid.ny,
          filename,
          mimeType,
          bytes: content.length,
          downloaded,
          content,
        },
      };
    },
  });

  registerHandle({
    name: 'data.exportSnapshotJson',
    category: 'export',
    description:
      'Export a bundled JSON archive containing the active ScenarioConfig, latest scalar telemetry, and selected 2D fields.',
    mutatesState: false,
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        fields: { type: 'array', items: { type: 'string', enum: FIELD_KEYS } },
        download: { type: 'boolean' },
        filename: { type: 'string' },
        pretty: { type: 'boolean' },
      },
    },
    execute: (args) => {
      const scenario = adapter.getScenario();
      const frame = adapter.getLatestFrame();
      const selectedFields = Array.isArray(args.fields) ? (args.fields as FieldKey[]) : undefined;
      const availableFields: Partial<Record<FieldKey, ArrayLike<number>>> = {
        ...(frame?.fields ?? {}),
      };
      if (!availableFields.d && (!selectedFields || selectedFields.includes('d'))) {
        availableFields.d = adapter.getBathymetryField?.() ?? evaluateBathymetry(scenario);
      }

      const step = frame?.step ?? 0;
      const timeSec = frame?.time ?? 0;
      const content = buildSnapshotJson({
        scenario,
        step,
        timeSec,
        telemetry: frame?.telemetry ?? null,
        fields: availableFields,
        selectedFields,
        pretty: args.pretty !== false,
      });
      const includedFields = (selectedFields ?? (Object.keys(availableFields) as FieldKey[])).filter(
        (k) => Boolean(availableFields[k]),
      );
      const filename =
        typeof args.filename === 'string' && args.filename.trim()
          ? args.filename.trim()
          : `${scenario.id}-snapshot-step${step}.json`;
      const mimeType = 'application/json;charset=utf-8';
      const downloaded = args.download === true ? doDownload(filename, content, mimeType) : false;

      return {
        ok: true,
        data: {
          step,
          timeSec,
          includedFields,
          filename,
          mimeType,
          bytes: content.length,
          downloaded,
          content,
        },
      };
    },
  });

  // Sync any extension-registered AI handles (Wave 2.5 X3 / Wave 3 & 4 extensions)
  if (options?.extensionRegistry) {
    const extRegistry = options.extensionRegistry;
    const extensionDisposers = new Map<string, () => void>();
    const syncExtensionHandles = () => {
      const currentDefs = extRegistry.listAiHandles();
      const currentNames = new Set(currentDefs.map((d) => d.name));
      for (const [name, dispose] of extensionDisposers.entries()) {
        if (!currentNames.has(name)) {
          dispose();
          extensionDisposers.delete(name);
        }
      }
      for (const def of currentDefs) {
        if (!extensionDisposers.has(def.name) || handles.get(def.name) !== def) {
          extensionDisposers.get(def.name)?.();
          extensionDisposers.set(def.name, registerHandle(def));
        }
      }
    };
    syncExtensionHandles();
    extRegistry.subscribe(syncExtensionHandles);
  }

  const invoke = async <T = unknown>(
    handleName: string,
    args?: Record<string, unknown>,
  ): Promise<AiHandleResult<T>> => {
    const t0 = nowMs();
    const def = handles.get(handleName);
    if (!def) {
      const durationMs = Math.max(0, nowMs() - t0);
      emit({ type: 'HANDLE_INVOKED', name: handleName, ok: false, durationMs });
      return {
        ok: false,
        error: `Unknown handle "${handleName}". Call listHandles() to inspect registered handles.`,
      };
    }

    const input = args ?? {};
    const validationErrors = validateValueAgainstSchema(input, def.parameters);
    if (validationErrors.length > 0) {
      const durationMs = Math.max(0, nowMs() - t0);
      emit({ type: 'HANDLE_INVOKED', name: handleName, ok: false, durationMs });
      return {
        ok: false,
        error: `Invalid arguments for "${handleName}": ${validationErrors.join('; ')}.`,
      };
    }

    let result: AiHandleResult<T>;
    try {
      result = (await def.execute(input)) as AiHandleResult<T>;
    } catch (err) {
      result = {
        ok: false,
        error: err instanceof Error ? err.message : String(err),
      };
    }

    const durationMs = Math.max(0, nowMs() - t0);
    if (result.spotlight) {
      adapter.setSpotlight?.(result.spotlight);
      emit({ type: 'SPOTLIGHT', directive: result.spotlight });
    }
    emit({ type: 'HANDLE_INVOKED', name: handleName, ok: result.ok, durationMs });
    if (def.mutatesState && result.ok) {
      emit({
        type: 'STATE_CHANGED',
        activeTab: adapter.getActiveTab(),
        scenarioId: adapter.getScenario().id,
      });
    }
    return result;
  };

  const subscribe = (listener: (event: ShelAiEvent) => void): (() => void) => {
    listeners.add(listener);
    return () => {
      listeners.delete(listener);
    };
  };

  return {
    schemaVersion: 'shel-ai-handles/v1',
    describe,
    listHandles,
    invoke,
    registerHandle,
    subscribe,
  };
}
