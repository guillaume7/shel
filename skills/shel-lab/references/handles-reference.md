# SHEL AI Handles & DOM Spotlight Reference (`shel-ai-handles/v1`)

Canonical reference for `window.__SHEL_LAB__` (defined in `docs/wasm-lab/CONTRACTS_AI.md` and `src/web-lab/src/contracts/aiHandles.ts`). Every handle is callable both from the built-in BYOK AI Assistant and remotely via `shel-lab live invoke <handle> --args '<json>' --cdp http://127.0.0.1:9222`.

---

## 1. Global Bridge API (`window.__SHEL_LAB__`)

```ts
interface ShelLabAiBridge {
  readonly schemaVersion: 'shel-ai-handles/v1';
  describe(): LabSnapshotSummary;
  listHandles(): AiHandleDescriptor[];
  invoke<T = unknown>(handleName: string, args?: Record<string, unknown>): Promise<AiHandleResult<T>>;
  registerHandle(def: AiHandleDefinition): () => void;
  subscribe(listener: (event: ShelAiEvent) => void): () => void;
}
```

### Standard Return Envelope (`AiHandleResult<T>`)

```json
{
  "ok": true,
  "data": {},
  "warnings": [],
  "spotlight": {
    "domHandle": "builder.cfl-banner",
    "title": "CFL Stability Updated",
    "message": "Reduced dt to 2 s (CFL = 0.034).",
    "durationMs": 4500
  }
}
```

On failure: `{ "ok": false, "error": "Human-readable reason" }`.

### `LabSnapshotSummary` (returned by `describe()` / `lab.describe`)

Contains:
- `schemaVersion`: `'shel-ai-handles/v1'`
- `activeTab`: current workspace tab (`'builder' | 'telemetry' | 'stencil' | 'lexicon' | ...`)
- `engineBackend`: `'wasm' | 'mock'`
- `simState`: `'idle' | 'running' | 'paused' | 'unstable' | 'error'`
- `scenario`: `{ id, name, nx, ny, dx, dy, dt, numSteps, integrator, coriolisEnabled, wettingDryingEnabled, tracerEnabled }`
- `stability`: `{ cfl, cMaxMs, suggestedSafeDt, rossbyRadiusM, status }`
- `telemetry`: `{ step, timeSec, totalEnergy, kineticEnergy, potentialEnergy, volume, maxEta, maxSpeed } | null`
- `availableHandles`: array of `{ name, category, description, mutatesState, parameters }`
- `domHandles`: array of currently mounted `data-shel-handle` strings

---

## 2. Core Handle Catalog (`X1`)

### Navigation & UI (`category: "navigation"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `lab.describe` | No | `{}` | Returns full `LabSnapshotSummary` (state, stability, telemetry, handles, DOM handles). |
| `lab.navigate` | Yes | `{ "tab": "builder" \| "telemetry" \| "stencil" \| "lexicon" }` | Switches the active workspace space. |
| `lab.highlightElement` | No | `{ "domHandle": "<id>", "title": "...", "message": "...", "durationMs"?: 4500 }` | Spotlights a `[data-shel-handle]` element with a callout for guided teaching. |
| `lab.clearHighlights` | No | `{}` | Dismisses active spotlight overlays. |
| `lab.openLexicon` | Yes | `{ "query"?: "...", "entryId"?: "..." }` | Opens the Lexicon space and optionally focuses a concept entry. |
| `lab.openStencil` | Yes | `{ "equation"?: "...", "topology"?: "...", "bcScheme"?: "..." }` | Opens the Stencil Method Kit configured to a specific equation/stencil. |

### Scenario & Setup (`category: "scenario"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `scenario.listPresets` | No | `{}` | Lists all curated SHEL presets (`IC-G`, `IC-B`, `C-SU`, `T-FT`, `WAKE`, `RUNUP`, `TIDE`, `DAM`). |
| `scenario.loadPreset` | Yes | `{ "presetId": "ic-b-gaussian-wave" }` | Loads a curated preset into Model Builder and updates stability metrics. |
| `scenario.get` | No | `{}` | Returns the full active `ScenarioConfig v1` JSON. |
| `scenario.patch` | Yes | `{ "patch": { ... } }` or dot-path updates | Applies partial parameter updates to the active scenario and returns recalculated stability. |
| `scenario.validate` | No | `{}` | Computes `cMaxMs`, `cfl`, `suggestedSafeDt`, `rossbyRadiusM`, `status`, and `warnings`. |
| `scenario.sculptBathymetry` | Yes | `{ "preset"?: "...", "params"?: { ... }, "operation"?: "...", "customDepth"?: number[] }` | Updates bathymetry preset, sculpts features (seamount, island, beach, canyon), or supplies custom depth. |
| `scenario.setBoundary` | Yes | `{ "side": "north"\|"south"\|"east"\|"west", "kind": "...", "sponge"?: {...}, "externalEta"?: {...} }` | Configures boundary condition kind, sponge damping, and external tidal forcing for a domain side. |

### Simulation Control (`category: "simulation"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `sim.init` | Yes | `{}` | Initializes the Rust WASM worker with the current `ScenarioConfig` and resets to step 0. |
| `sim.play` | Yes | `{ "stepsPerFrame"?: 4, "targetFps"?: 30 }` | Starts continuous simulation playback in Live Lab. |
| `sim.pause` | Yes | `{}` | Pauses simulation playback. |
| `sim.step` | Yes | `{ "count": 10 }` | Advances the simulation by an exact integer number of steps. |
| `sim.runUntil` | Yes | `{ "steps": 200 }` or `{ "timeSec": 600 }` | Runs synchronously/batched until target step or simulation time, returning final telemetry. |
| `sim.reset` | Yes | `{}` | Resets the active simulation back to initial conditions (step 0). |

### Telemetry & Viewports (`category: "telemetry"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `telemetry.getSummary` | No | `{}` | Returns latest `ScalarTelemetry` (energy, volume, enstrophy, OW, CFL, extrema, wet fraction). |
| `telemetry.getFieldStats` | No | `{ "field": "eta" \| "speed" \| "curl_t" \| ... }` | Returns min, max, mean, RMS, and wet-cell statistics for any of the 14 fields. |
| `telemetry.sampleTransect` | No | `{ "field": "eta", "axis": "x"\|"y", "index": 32 }` or `{ "x0", "y0", "x1", "y1" }` | Extracts a 1D cross-section profile across the 2D field. |
| `telemetry.addProbe` | Yes | `{ "label": "P1", "ix": 32, "iy": 32, "color"?: "#38bdf8" }` | Places a mooring probe at grid cell `(ix, iy)`. |
| `telemetry.removeProbe` | Yes | `{ "probeId": "..." }` | Removes a mooring probe by ID. |
| `telemetry.setView` | Yes | `{ "map2dField"?: "eta", "colormap"?: "rdbu", "surface3dField"?: "eta", "overlays"?: {...} }` | Switches 2D/3D viewport fields, colormaps, and vector/contour overlays. |

### Input & Output Data Export (`category: "export"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `data.exportScenarioJson` | Yes | `{ "download"?: true }` | Returns and/or downloads `ScenarioConfig v1` JSON. |
| `data.exportShareUrl` | No | `{ "includeLargeArrays"?: false }` | Generates a reproducible `#scenario=<base64url>` link. |
| `data.exportTelemetryCsv` | Yes | `{ "download"?: true }` | Exports full time-series telemetry CSV. |
| `data.exportFieldCsv` | Yes | `{ "field": "eta", "download"?: true }` | Exports the current 2D field matrix as CSV (`ny × nx`). |
| `data.exportSnapshotJson` | Yes | `{ "download"?: true }` | Exports full `ExportedSnapshot` JSON (scenario + telemetry + active fields). |

---

## 3. Client-Side Second Brain Handles (`X3`, `category: "second_brain"`)

| Handle | Mutates | Key Arguments | Purpose |
| --- | --- | --- | --- |
| `brain.search` | No | `{ "query": "flather sponge", "limit"?: 5 }` | BM25 search over seeded tutorials, science/numerics notes, and user experiment logs. |
| `brain.read` | No | `{ "id": "tutorial/live-lab-space" }` | Reads full Markdown body, tags, outgoing `[[wikilinks]]`, and backlinks of a note. |
| `brain.upsertNote` | Yes | `{ "id": "...", "title": "...", "category": "user_note", "tags": [...], "bodyMarkdown": "..." }` | Creates or updates a Markdown note (automatically parses `[[wikilinks]]`). |
| `brain.logExperiment` | Yes | `{ "title": "...", "hypothesis": "...", "observations": "...", "tags"?: [...] }` | Logs a structured experiment note linked to current scenario + telemetry + `#scenario=` hash. |
| `brain.listNotes` | No | `{ "category"?: "experiment", "tag"?: "..." }` | Lists notes filtered by category (`tutorial`, `science`, `numerics`, `experiment`, `user_note`) or tag. |
| `brain.exportMarkdown` | Yes | `{}` | Triggers download of the user's Obsidian-compatible Markdown vault bundle. |

---

## 4. Canonical DOM Handles (`data-shel-handle`)

Use these exact strings with `lab.highlightElement`:

- **Top Navigation:**
  `nav.tab.builder`, `nav.tab.telemetry`, `nav.tab.stencil`, `nav.tab.lexicon`, `nav.share`, `nav.ai-assistant`
- **Model Builder:**
  `builder.presets`, `builder.grid`, `builder.time`, `builder.cfl-banner`, `builder.bathymetry`, `builder.sculptor`, `builder.surface-ic`, `builder.physics`, `builder.obc-compass`, `builder.wetdry`, `builder.launch`
- **Live Lab (Telemetry):**
  `telemetry.transport`, `telemetry.map2d`, `telemetry.map2d.field`, `telemetry.map2d.colormap`, `telemetry.map2d.overlays`, `telemetry.surface3d`, `telemetry.surface3d.field`, `telemetry.probes`, `telemetry.transect`, `telemetry.charts`, `telemetry.export`
- **Stencil Lab:**
  `stencil.equation`, `stencil.topology`, `stencil.bc-scheme`, `stencil.canvas`, `stencil.formula`, `stencil.apply`
- **Lexicon:**
  `lexicon.search`, `lexicon.categories`, `lexicon.entry`

---

## 5. `shel-lab live` CDP Usage Examples

1. Launch Chromium/Chrome with remote debugging enabled:
   ```bash
   chromium --remote-debugging-port=9222 https://guillaume7.github.io/shel/
   ```
2. Query live state:
   ```bash
   shel-lab live describe --cdp http://127.0.0.1:9222
   ```
3. Load a preset, highlight the CFL banner, and advance 100 steps:
   ```bash
   shel-lab live invoke scenario.loadPreset --args '{"presetId":"coastal-sloping-beach"}' --cdp http://127.0.0.1:9222
   shel-lab live invoke lab.highlightElement --args '{"domHandle":"builder.wetdry","title":"Wetting & Drying","message":"hDry = 0.05 m prevents dry-cell division blow-ups."}' --cdp http://127.0.0.1:9222
   shel-lab live invoke sim.init --cdp http://127.0.0.1:9222
   shel-lab live invoke sim.runUntil --args '{"steps":100}' --cdp http://127.0.0.1:9222
   ```
