# SHEL WASM Numerical Laboratory — Frozen AI-Agency, Second-Brain & BYOK Contracts (`CONTRACTS_AI`)

**Applies to:** Wave 2.5 (`X1–X4`) and all future Wave 3/4 extensions (`A1–A4`, `B1–B4`)  
**Frozen in:** Gate `X0` (`src/web-lab/src/contracts/{aiHandles,secondBrain,aiProvider}.ts` + `src/web-lab/src/app/labExtensionRegistry.ts`)  
**Compatibility Rule:** 100% additive; never modifies `ScenarioConfig v1` or `WorkerProtocol v1` wire formats.

---

## 1. AI-Friendly Handle Contract (`src/web-lab/src/contracts/aiHandles.ts`)

Every AI-callable action in SHEL is registered as a typed, JSON-Schema-described handle shared by:
- `window.__SHEL_LAB__` (for browser automation, Playwright, `shel-lab --live-url`, and progressive WebMCP), AND
- The built-in BYOK AI Assistant (`X4`) tool-calling loop!

```ts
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

export interface AiHandleDefinition<TArgs = Record<string, unknown>, TResult = unknown> {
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

export interface AiHandleResult<T = unknown> {
  ok: boolean;
  data?: T;
  warnings?: string[];
  error?: string;
  /** Optional UI element handle to spotlight after execution */
  spotlight?: SpotlightDirective;
}

export interface SpotlightDirective {
  /** Matches `[data-shel-handle="<domHandle>"]` */
  domHandle: string;
  title: string;
  message: string;
  durationMs?: number;
}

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

/** Mounted globally at `window.__SHEL_LAB__` */
export interface ShelLabAiBridge {
  readonly schemaVersion: 'shel-ai-handles/v1';
  describe(): LabSnapshotSummary;
  listHandles(): Array<Omit<AiHandleDefinition, 'execute'>>;
  invoke<T = unknown>(
    handleName: string,
    args?: Record<string, unknown>,
  ): Promise<AiHandleResult<T>>;
  registerHandle(def: AiHandleDefinition): () => void;
  subscribe(listener: (event: ShelAiEvent) => void): () => void;
}

export type ShelAiEvent =
  | { type: 'HANDLE_INVOKED'; name: string; ok: boolean; durationMs: number }
  | { type: 'STATE_CHANGED'; activeTab: string; scenarioId: string }
  | { type: 'SPOTLIGHT'; directive: SpotlightDirective | null };
```

### Canonical Core Handle Names (`X1`)
- **Navigation & UI:** `lab.describe`, `lab.navigate`, `lab.highlightElement`, `lab.clearHighlights`, `lab.openLexicon`, `lab.openStencil`
- **Scenario & Setup:** `scenario.listPresets`, `scenario.loadPreset`, `scenario.get`, `scenario.patch`, `scenario.validate`, `scenario.sculptBathymetry`, `scenario.setBoundary`
- **Simulation Control:** `sim.init`, `sim.play`, `sim.pause`, `sim.step`, `sim.runUntil`, `sim.reset`
- **Telemetry & Viewports:** `telemetry.getSummary`, `telemetry.getFieldStats`, `telemetry.sampleTransect`, `telemetry.addProbe`, `telemetry.removeProbe`, `telemetry.setView`
- **Input & Output Data Export:** `data.exportScenarioJson`, `data.exportShareUrl`, `data.exportTelemetryCsv`, `data.exportFieldCsv`, `data.exportSnapshotJson`

### Canonical DOM Handle Naming Convention (`data-shel-handle`)
Every key interactive element carries `data-shel-handle="<space>.<control>"`:
- Top nav: `nav.tab.builder`, `nav.tab.telemetry`, `nav.tab.stencil`, `nav.tab.lexicon`, `nav.share`, `nav.ai-assistant`
- Model Builder: `builder.presets`, `builder.grid`, `builder.time`, `builder.cfl-banner`, `builder.bathymetry`, `builder.sculptor`, `builder.surface-ic`, `builder.physics`, `builder.obc-compass`, `builder.wetdry`, `builder.launch`
- Live Lab: `telemetry.transport`, `telemetry.map2d`, `telemetry.map2d.field`, `telemetry.map2d.colormap`, `telemetry.map2d.overlays`, `telemetry.surface3d`, `telemetry.surface3d.field`, `telemetry.probes`, `telemetry.transect`, `telemetry.charts`, `telemetry.export`
- Stencil Lab: `stencil.equation`, `stencil.topology`, `stencil.bc-scheme`, `stencil.canvas`, `stencil.formula`, `stencil.apply`
- Lexicon: `lexicon.search`, `lexicon.categories`, `lexicon.entry`

---

## 2. Client-Side Second Brain Contract (`src/web-lab/src/contracts/secondBrain.ts`)

```ts
export type BrainNoteCategory =
  | 'tutorial'
  | 'science'
  | 'numerics'
  | 'experiment'
  | 'user_note';

export interface BrainNote {
  /** Slug ID, e.g. 'tutorial/live-lab-space' or 'experiment/2026-12-03-icb-tuning' */
  id: string;
  title: string;
  category: BrainNoteCategory;
  tags: string[];
  /** Outgoing [[wikilink]] note IDs parsed automatically from bodyMarkdown */
  links: string[];
  source: 'seed' | 'assistant' | 'user';
  pinned?: boolean;
  /** Optional reproducible SHEL #scenario= token linked to this note */
  scenarioHash?: string;
  createdAt: string;   // ISO-8601
  updatedAt: string;   // ISO-8601
  bodyMarkdown: string;
}

export interface BrainSearchHit {
  note: BrainNote;
  score: number;
  snippet: string;
  matchedTerms: string[];
}

export interface ExperimentLogInput {
  title: string;
  hypothesis: string;
  observations: string;
  tags?: string[];
  scenarioSummary: Record<string, unknown>;
  telemetrySummary?: Record<string, unknown>;
  scenarioHash?: string;
}

export interface SecondBrainStore {
  init(): Promise<void>;
  listNotes(filter?: { category?: BrainNoteCategory; tag?: string }): Promise<BrainNote[]>;
  getNote(id: string): Promise<BrainNote | null>;
  upsertNote(
    note: Omit<BrainNote, 'links' | 'createdAt' | 'updatedAt'> & {
      createdAt?: string;
      updatedAt?: string;
    },
  ): Promise<BrainNote>;
  deleteNote(id: string): Promise<boolean>;
  search(query: string, limit?: number): Promise<BrainSearchHit[]>;
  getBacklinks(id: string): Promise<BrainNote[]>;
  logExperiment(input: ExperimentLogInput): Promise<BrainNote>;
  exportBundleJson(): Promise<string>;
  exportObsidianMarkdownFiles(): Promise<Array<{ path: string; content: string }>>;
  importBundle(payload: string | Array<{ path: string; content: string }>): Promise<{ imported: number }>;
  resetSeedNotes(): Promise<void>;
}
```

### Canonical Second Brain AI Handles (`X3`)
- `brain.search` — BM25 search across tutorials, science, numerics, and user experiment notes
- `brain.read` — Read full Markdown + backlinks of a note by ID
- `brain.upsertNote` — Create or update a note (automatically extracts `[[wikilinks]]`)
- `brain.logExperiment` — Log a structured experiment record from current scenario + telemetry
- `brain.listNotes` — List notes by category/tag
- `brain.exportMarkdown` — Trigger download of the user's Obsidian-compatible Markdown bundle

---

## 3. BYOK Multi-Provider Contract (`src/web-lab/src/contracts/aiProvider.ts`)

```ts
export type ProviderId =
  | 'gemini'
  | 'openai'
  | 'anthropic'
  | 'github_models'
  | 'openai_compatible';

export interface ProviderConfig {
  provider: ProviderId;
  apiKey: string;
  model: string;
  /** Optional override for self-hosted proxy, Ollama, LM Studio, or `shel-lab relay` */
  baseUrl?: string;
  storageMode: 'session' | 'local';
}

export interface ModelDescriptor {
  id: string;
  label: string;
  provider: ProviderId;
  supportsTools: boolean;
  contextWindow?: number;
  recommended?: boolean;
}

export interface ToolCallRequest {
  id: string;
  name: string;
  arguments: Record<string, unknown>;
}

export interface ChatTurnMessage {
  id: string;
  role: 'system' | 'user' | 'assistant' | 'tool';
  content: string;
  timestamp: string;
  toolCalls?: ToolCallRequest[];
  toolCallId?: string;
  toolName?: string;
  toolOk?: boolean;
}

export interface ProviderCompletionResponse {
  text: string;
  toolCalls: ToolCallRequest[];
  usage?: { inputTokens?: number; outputTokens?: number };
  finishReason?: string;
}

export interface AiProviderAdapter {
  readonly id: ProviderId;
  readonly displayName: string;
  readonly defaultBaseUrl: string;
  readonly keyPlaceholder: string;
  readonly docsUrl: string;
  readonly supportsDirectBrowserCors: 'native' | 'conditional_relay';
  /** Dynamically query the provider API using the user's token to list available models */
  listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]>;
  /** Execute one chat completion turn with JSON-Schema tool declarations */
  complete(params: {
    apiKey: string;
    model: string;
    baseUrl?: string;
    messages: ChatTurnMessage[];
    tools: Array<{ name: string; description: string; parameters: JsonSchema }>;
    signal?: AbortSignal;
    onTokenDelta?: (delta: string) => void;
  }): Promise<ProviderCompletionResponse>;
}
```

---

## 4. Shared Extension Registry (`src/web-lab/src/app/labExtensionRegistry.ts`)

Created in Gate `X0` and shared across **Wave 2.5**, **Wave 3 (`A1–A4`)**, and **Wave 4 (`B1–B4`)**:
- `registerWorkspaceTab(...)` — `A1` Twin Diff, `A2` Dispersion Lab
- `registerLiveLabDrawer(...)` — `A4` Force Balance, `B3` Perturb & Drifters, `B4` Baroclinic Controls
- `registerPresetPack(...)` — `A3` Dam-Break/Shocks, `B1` Gyres & Kelvin, `B4` Internal Waves
- `registerBathymetrySourceTool(...)` — `B2` Real Bathymetry Importer
- `registerAiHandle(...)` — `X1` Core Handles, `X3` Second Brain Handles, plus any Wave 3/4 handle!
- `registerTutorialSeedNotes(...)` — Allows Wave 3 & 4 modules to inject their own tutorial & science pages into the client-side Second Brain automatically!
