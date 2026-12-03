/**
 * Frozen Wave 2.5 AI-Handle Contract (`shel-ai-handles/v1`).
 *
 * Shared across:
 * - Stream X1 (In-browser AI handles, exporters & Spotlight overlay)
 * - Stream X2 (Portable AI Skill + shel-lab CLI live browser bridge)
 * - Stream X3 (Client-side Second Brain tools)
 * - Stream X4 (Built-in BYOK AI Assistant tool-calling loop)
 * - Future Wave 3/4 extensions (A1-A4, B1-B4)
 */

export type JsonSchema = {
  type: 'object' | 'string' | 'number' | 'integer' | 'boolean' | 'array';
  description?: string;
  enum?: Array<string | number>;
  minimum?: number;
  maximum?: number;
  items?: JsonSchema;
  properties?: Record<string, JsonSchema>;
  required?: string[];
  additionalProperties?: boolean;
};

export type HandleCategory =
  | 'navigation'
  | 'scenario'
  | 'simulation'
  | 'telemetry'
  | 'export'
  | 'second_brain'
  | 'extension';

export interface SpotlightDirective {
  /** Matches `[data-shel-handle="<domHandle>"]` */
  domHandle: string;
  title: string;
  message: string;
  durationMs?: number;
}

export interface AiHandleResult<T = unknown> {
  ok: boolean;
  data?: T;
  warnings?: string[];
  error?: string;
  /** Optional UI element handle to spotlight after execution */
  spotlight?: SpotlightDirective;
}

export interface AiHandleDefinition<
  TArgs = Record<string, unknown>,
  TResult = unknown,
> {
  /** Dot-namespaced canonical handle ID, e.g. 'scenario.patch', 'sim.runUntil', 'brain.search' */
  name: string;
  category: HandleCategory;
  description: string;
  /** True when the handle mutates scenario/simulation state or triggers downloads */
  mutatesState: boolean;
  /** True when Safe Mode should ask user confirmation before agent auto-execution */
  requiresConfirmation?: boolean;
  parameters: JsonSchema;
  execute: (args: TArgs) => Promise<AiHandleResult<TResult>> | AiHandleResult<TResult>;
}

export type AiHandleDescriptor = Omit<AiHandleDefinition, 'execute'>;

export interface LabSnapshotSummary {
  schemaVersion: 'shel-ai-handles/v1';
  activeTab: string;
  engineBackend: 'wasm' | 'mock';
  simState: 'idle' | 'running' | 'paused' | 'unstable' | 'error';
  scenario: {
    id: string;
    name: string;
    nx: number;
    ny: number;
    dx: number;
    dy: number;
    dt: number;
    numSteps: number;
    integrator: string;
    coriolisEnabled: boolean;
    wettingDryingEnabled: boolean;
    tracerEnabled: boolean;
  };
  stability: {
    cfl: number;
    cMaxMs: number;
    suggestedSafeDt: number;
    rossbyRadiusM: number | null;
    status: 'safe' | 'caution' | 'danger';
  };
  telemetry: {
    step: number;
    timeSec: number;
    totalEnergy: number;
    kineticEnergy: number;
    potentialEnergy: number;
    volume: number;
    maxEta: number;
    maxSpeed: number;
  } | null;
  availableHandles: Array<{
    name: string;
    category: HandleCategory;
    description: string;
    mutatesState: boolean;
    parameters: JsonSchema;
  }>;
  domHandles: string[];
}

export type ShelAiEvent =
  | { type: 'HANDLE_INVOKED'; name: string; ok: boolean; durationMs: number }
  | { type: 'STATE_CHANGED'; activeTab: string; scenarioId: string }
  | { type: 'SPOTLIGHT'; directive: SpotlightDirective | null };

/** Mounted globally at `window.__SHEL_LAB__` */
export interface ShelLabAiBridge {
  readonly schemaVersion: 'shel-ai-handles/v1';
  describe(): LabSnapshotSummary;
  listHandles(): AiHandleDescriptor[];
  invoke<T = unknown>(
    handleName: string,
    args?: Record<string, unknown>,
  ): Promise<AiHandleResult<T>>;
  registerHandle(def: AiHandleDefinition): () => void;
  subscribe(listener: (event: ShelAiEvent) => void): () => void;
}

declare global {
  interface Window {
    __SHEL_LAB__?: ShelLabAiBridge;
  }
}
