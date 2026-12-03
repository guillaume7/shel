# Handoff Brief — Stream `X1`: In-Browser AI-Friendly Handles, Data Exporters & Visual Spotlight Engine

- **Wave:** 2.5 (Transversal AI-Native Agency)
- **Git Branch:** `feat/x1-ai-handles` (branched from `develop` after Gate `X0`)
- **Language / Stack:** TypeScript, React 19
- **Rust Changes Required:** **None**
- **Exclusive Owned Paths:** `src/web-lab/src/features/ai-handles/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/*`, `src/web-lab/src/features/builder/{presets,physics,fieldSynthesis,serialization}.ts`, `src/web-lab/src/features/telemetry/telemetryStore.ts`

---

## 1. Mission

Build SHEL's unified **AI-Handle Command Bus (`window.__SHEL_LAB__`)**, **Input/Output Data Exporters**, and **Visual UI Spotlight Engine** so both external agents (`X2` CLI / Playwright / WebMCP) and the built-in BYOK AI Assistant (`X4`) can inspect, navigate, configure, sculpt, run, probe, highlight, and export data from SHEL with full type safety and physics validation.

---

## 2. Core Modules to Implement (`src/web-lab/src/features/ai-handles/`)

1. **`domHandles.ts`** — Canonical exported catalog (`DOM_HANDLES`) of every `data-shel-handle` identifier across Model Builder, Live Lab, C-Grid Stencil Lab, and Lexicon, plus `queryDomHandle(id)` helper.
2. **`handleRegistry.ts`** — Implements `ShelLabAiBridge` (`schemaVersion: 'shel-ai-handles/v1'`):
   - Dependency-injected adapter interface (`LabControlAdapter`) decoupled from React internals so every handle can be unit-tested cleanly without mounting the full app!
   - Registers all **25 core handles** with strict JSON-Schema parameter validation:
     - **Navigation & Guidance:**
       - `lab.describe` — returns full `LabSnapshotSummary` (active tab, scenario summary, live CFL/$R_d$, latest telemetry, available handles, active DOM handles).
       - `lab.navigate` — switches workspace tab (`builder | telemetry | stencil | lexicon` or registered Wave 3/4 extension tabs).
       - `lab.highlightElement` / `lab.clearHighlights` — activates/clears visual spotlight ring + educational callout tooltip over any `data-shel-handle` (automatically navigates to the owning tab if needed!).
       - `lab.openLexicon` — opens contextual KaTeX Lexicon drawer on a specific term ID.
       - `lab.openStencil` — opens C-Grid Stencil Lab pre-selected to `(property, topology, bitmask, bcScheme)`.
     - **Scenario Setup, Tuning & Validation:**
       - `scenario.listPresets` — returns all 8+ presets with physical descriptions, `dx`, `dt`, `cfl`, and teaching focus.
       - `scenario.loadPreset` — loads preset by ID and optionally initializes the engine.
       - `scenario.get` — returns current `ScenarioConfig` (optionally omitting bulky `customDepth` arrays unless `includeArrays: true`).
       - `scenario.patch` — merges partial `ScenarioConfig` via `applyScenarioPatch`, immediately recomputes `computeStabilityMetrics` (`cfl`, `cMaxMs`, `suggestedSafeDt`, `rossbyRadiusM`), and returns structured warnings if `cfl > 0.5`!
       - `scenario.validate` — pure validation pass checking CFL, grid bounds (`8 <= nx,ny <= 256`), depth positivity (or wetting-drying consistency), and cell Péclet number $\text{Pe}_{\text{num}}$.
       - `scenario.sculptBathymetry` — programmatic bathymetry sculptor applying ordered operations (`flatten`, `seamount`, `trench`, `sloping_beach`, `island_circle`, `land_rect`, `channel_strait`) directly into `bathymetry.customDepth`!
       - `scenario.setBoundary` — configures `north | south | east | west | all` OBC kind (`closed_noslip | closed_freeslip | radiative | flather | neumann`), tangential radiation, active tidal forcing (`amplitude`, `periodSec`, `phaseRad`), and cosine sponge (`widthCells`, `gamma`).
     - **Simulation Execution:**
       - `sim.init`, `sim.play`, `sim.pause`, `sim.reset`, `sim.step({ count })`
       - `sim.runUntil({ maxSteps, targetTimeSec?, stopOnUnstable? })` — deterministically steps the worker in batches until target step or simulated time is reached, returning final telemetry + summary delta (`ΔTE/TE₀`, `ΔVolume`, `max|η|`, `max|u|`, `unstable`)!
     - **Telemetry, Probing & Dual-Colormap View Control:**
       - `telemetry.getSummary` — latest scalar telemetry + energy/volume drift since `t=0`.
       - `telemetry.getFieldStats({ fieldKey })` — computes `min`, `max`, `mean`, `rms`, `l2`, wet-cell count, and `(ix, iy)` locations of extrema for any of the 14+ fields!
       - `telemetry.sampleTransect({ axis: 'x' | 'y', index })` — returns 1D cross-section arrays `{ coordM, eta, depth, speed }`.
       - `telemetry.addProbe` / `telemetry.removeProbe` — adds/removes virtual mooring probes and returns their latest readings.
       - `telemetry.setView` — sets independent 2D and 3D fields (`map2dField`, `map3dField`), colormaps, quivers, streamlines, bathymetry contours, and 3D visibility!
     - **Input & Output Data Exporters (`exporters.ts`):**
       - `data.exportScenarioJson({ download?: boolean })` — formatted `ScenarioConfig` JSON (input archive!).
       - `data.exportShareUrl()` — reproducible `#scenario=` URL hash.
       - `data.exportTelemetryCsv({ download?: boolean })` — full time-series CSV (`step,time_s,TE_J,KE_J,PE_J,volume_m3,enstrophy,okubo_weiss,max_eta_m,max_speed_ms,cfl,wet_fraction,tracer_mass`).
       - `data.exportFieldCsv({ fieldKey, download?: boolean })` — 2D `(ny × nx)` numeric grid CSV with metadata comment header (`# field, step, time_s, dx, dy, nx, ny`).
       - `data.exportSnapshotJson({ fields?, download?: boolean })` — bundled input scenario + telemetry + selected 2D fields JSON.
3. **`windowBridge.ts`** — Mounts `window.__SHEL_LAB__`, supports `window.postMessage` RPC (`{ source: 'shel-ai-rpc', id, handle, args }` → `{ source: 'shel-ai-rpc-reply', id, result }`), and checks for experimental WebMCP (`navigator.modelContext?.registerTool`) with graceful no-op fallback.
4. **`SpotlightOverlay.tsx`** — Renders an animated non-blocking focus ring + floating callout card pointing directly at `[data-shel-handle="..."]` with a **Dismiss** button and Escape key handler.

---

## 3. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/ai-handles/__tests__/aiHandles.test.ts`:
  - `lab.describe` returns valid `shel-ai-handles/v1` snapshot with all 25 core handles and valid JSON Schemas.
  - `scenario.patch` detects unsafe CFL (`dt = 500s`) and returns structured `warnings` + `suggestedSafeDt`.
  - `scenario.sculptBathymetry` builds seamounts, trenches, islands, and sloping beaches cleanly with exact `ny × nx` length.
  - `data.exportTelemetryCsv` and `data.exportFieldCsv` emit valid RFC-4180 CSV with accurate numeric values and metadata headers.
  - `registerHandle` dynamically adds & removes Wave 3/4 extension handles cleanly.
  - `SpotlightOverlay` renders callout for a mounted `[data-shel-handle]` element and dismisses cleanly.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside `src/web-lab/src/features/ai-handles/**`.
