# SHEL WASM Laboratory — Frozen Cross-Stream Contracts (`v1`)

> **Freeze Rule**: Stream 0 creates and freezes the TypeScript interfaces in `src/web-lab/src/contracts/` and the Rust structs/exports in `src/wasm-engine/src/{config,lib}.rs`.
> **Wave 1 streams (Streams 1–4) MUST NOT break or rename any frozen contract type.** Additive optional fields are allowed only via a coordinator amendment logged in `PROGRAM_BOARD.md`.

---

## 1. `ScenarioConfig` (`v1`) — Shared Between Builder (Stream 2), WASM Engine (Stream 1), and Stencil Method Kit (Stream 4)

All physical quantities are in **SI units** (`m`, `s`, `kg/m³`, `m/s`, `m²/s`, `1/s`). Arrays are **row-major `(ny, nx)`** where index `0` is South/West (`j = 0` south, `j = ny-1` north, `i = 0` west, `i = nx-1` east), matching Python SHEL and transposed MATLAB `(M, N)`.

### Top-Level Schema
- `schemaVersion: "shel-scenario/v1"`
- `id: string`, `name: string`, `description: string`
- `grid`: `{ nx, ny, dx, dy, xOrigin, yOrigin }`
- `time`: `{ dt, numSteps, asselinNu, integrator: "leapfrog_asselin" | "rk2_heun" }`
- `physics`:
  - `gravity` (`9.81`)
  - `rho0` (`1033.0`)
  - `coriolis`: `{ enabled, mode: "f_plane" | "beta_plane", f0, beta, latitudeDeg? }`
  - `viscosity`: `{ enabled, nu, scheme: "laplacian_matlab" | "biharmonic" }`
  - `advection`: `{ enabled, scheme: "centered_flux_matlab" | "upwind_first" }`
  - `bottomFriction`: `{ scheme: "none" | "linear" | "loglaw_matlab", linearDragR, roughnessLb, karman }`
  - `wind`: `{ enabled, scheme: "matlab_piecewise" | "constant_cd", uWind, vWind, rhoAir }`
- `boundaryConditions`:
  - `openBoundaryNumerics: "matlab" | "legacy"`
  - `noslipWalls: boolean`
  - `sides`: `{ north, south, east, west }` each `{ kind: BoundaryKind, tangentialRadiation: boolean, sponge: { enabled, widthCells, gamma }, externalEta: { enabled, amplitude, periodSec, phaseRad } }`
  - `BoundaryKind = "closed_noslip" | "closed_freeslip" | "radiative" | "flather" | "neumann"`
- `wettingDrying`:
  - `{ enabled, hDry, hMin, dragRampDepth }`
- `bathymetry`:
  - `{ preset: "flat" | "bump" | "seamount" | "step" | "island" | "sloping_beach" | "canyon" | "custom", params: Record<string, number>, customDepth?: number[] }`
  - Convention: `d > 0` underwater depth, `d < 0` dry land / elevated terrain (`-99` static land sentinel when `wettingDrying.enabled == false`; realistic terrain elevation `-d` when `wettingDrying.enabled == true`).
- `initialElevation`:
  - `{ preset: "flat" | "gaussian" | "dipole" | "dam_break" | "plane_wave" | "geostrophic_from_u" | "custom", params: Record<string, number>, customEta?: number[] }`
- `initialVelocity`:
  - `{ preset: "zero" | "geostrophic_gyre" | "uniform_jet" | "solid_body", params: Record<string, number> }`
- `tracer`:
  - `{ enabled, diffusivityK, initPreset: "cylinder" | "gaussian" | "stripe" | "custom", params: Record<string, number>, customTracer?: number[] }`

---

## 2. `WasmEngineABI` (`v1`) — Rust `#[wasm_bindgen]` Exports (`src/wasm-engine/src/lib.rs`)

```rust
#[wasm_bindgen]
pub struct ShelEngine { /* pre-allocated flat Vec<f64> buffers */ }

#[wasm_bindgen]
impl ShelEngine {
    /// Construct & initialize from ScenarioConfig v1 JSON string.
    #[wasm_bindgen(constructor)]
    pub fn new(config_json: &str) -> Result<ShelEngine, JsValue>;

    /// Re-initialize in place from a new ScenarioConfig v1 JSON string.
    pub fn reset(&mut self, config_json: &str) -> Result<(), JsValue>;

    /// Advance `n_steps` hydrodynamic steps (with adaptive tracer sub-stepping).
    /// Returns false if NaN/Inf instability occurred.
    pub fn step_n(&mut self, n_steps: u32) -> bool;

    /// Compute diagnostics fields (curl_w, shearrate_w, strechrate_t, divergence_t,
    /// okubo_weiss, pv_t, speed_t) and scalar telemetry for the current state.
    pub fn compute_diagnostics(&mut self);

    /// Return current ScalarTelemetry as JSON string (small, ~350 bytes).
    pub fn telemetry_json(&self) -> String;

    /// Grid dimensions and current step/time metadata.
    pub fn nx(&self) -> usize;
    pub fn ny(&self) -> usize;
    pub fn step_count(&self) -> u64;
    pub fn sim_time(&self) -> f64;
    pub fn tracer_steps(&self) -> u64;

    /// Export Float32 visualization buffer (packed into internal f32 scratch) for zero-copy slice read.
    /// FieldId: 0=eta, 1=H, 2=d, 3=u_t, 4=v_t, 5=speed, 6=curl_t, 7=divergence_t,
    ///          8=strechrate_t, 9=shearrate_t, 10=okubo_weiss, 11=pv_t, 12=tracer, 13=wet_mask
    pub fn pack_field_f32(&mut self, field_id: u32) -> *const f32;
    pub fn field_f32_len(&self) -> usize;

    /// Direct f64 pointers into linear memory for exact verification / mooring probes / snapshots.
    pub fn eta_ptr(&self) -> *const f64;
    pub fn u_ptr(&self) -> *const f64;
    pub fn v_ptr(&self) -> *const f64;
    pub fn h_ptr(&self) -> *const f64;
    pub fn d_ptr(&self) -> *const f64;
    pub fn tracer_ptr(&self) -> *const f64;
    pub fn mask_t_ptr(&self) -> *const u8;

    /// Sample exact state at fractional grid cell (iy, ix) for virtual mooring probes.
    pub fn sample_probe_json(&self, iy: usize, ix: usize) -> String;
}
```

---

## 3. `WorkerProtocol` (`v1`) — Main Thread ↔ Simulation Web Worker (`src/web-lab/src/contracts/worker.ts`)

### Commands (Main → Worker)
- `{ type: "INIT", scenario: ScenarioConfig }`
- `{ type: "PLAY", stepsPerFrame: number, targetFps: number, activeFields: FieldKey[] }`
- `{ type: "PAUSE" }`
- `{ type: "STEP", count: number, activeFields: FieldKey[] }`
- `{ type: "SET_ACTIVE_FIELDS", activeFields: FieldKey[] }`
- `{ type: "SET_PROBES", probes: MooringProbeSpec[] }`
- `{ type: "EXPORT_SNAPSHOT" }`

### Events (Worker → Main)
- `{ type: "READY", nx, ny, dx, dy, bathymetry: Float32Array, staticMask: Uint8Array }` (buffers transferred)
- `{ type: "FRAME", step, time, cfl, unstable, telemetry: ScalarTelemetry, fields: Partial<Record<FieldKey, Float32Array>>, probeSamples: Record<string, ProbeSample>, stepMs: number }` (Float32Arrays transferred)
- `{ type: "STATUS", state: "idle" | "running" | "paused" | "unstable" | "error", message?: string }`
- `{ type: "SNAPSHOT", snapshot: ExportedSnapshot }`

---

## 4. `StencilSpec` (`v1`) — Arakawa C-Grid Stencil Explorer (`src/web-lab/src/contracts/stencils.ts`)

- **Properties**: `"waterlevel_continuity" | "momentum_u" | "momentum_v" | "tracer"`
- **Momentum Sub-Terms**: `"full" | "pressure_gradient" | "advection" | "viscosity" | "coriolis" | "forcings"`
- **Tracer Sub-Terms**: `"full" | "upwind_advection" | "diffusion" | "adaptive_dt"`
- **Topology Class**: `"inner" | "closed" | "open" | "dry_wet"`
- **Boundary Bitmask**: `N = 1, E = 2, S = 4, W = 8` (`0..15` covers `inner = 0` and all 15 non-empty N/S/E/W combinations!)
- **Wall Slip Mode** (when `closed`): `"noslip" | "freeslip"`
- **Open BC Mode** (when `open`): `"radiative" | "flather" | "neumann" | "radiatetan" | "sponge"`
- **Stencil Evaluation Output**:
  - `targetNode: StencilNodeRef` (grid type `T | U | V | W`, offset `(di, dj)`, time level `n+1`)
  - `contributingNodes: StencilContributor[]` (node ref, role/term tag, sign `+1 | -1 | 0`, weight formula, active/masked flag, hover explanation)
  - `fluxArrows: StencilArrow[]` (from/to node, label, active/zeroed)
  - `wallSegments: BoundarySegment[]` (edge, kind: `closed_noslip | closed_freeslip | open | dry`)
  - `latexFormula: string` (exact KaTeX discrete stencil specialized for the selected bitmask & BC!)
  - `pseudocode: string` (exact SHEL reference stencil lines)
  - `secretRecipeNote?: string` (e.g., open-boundary `RHSeta = 0`, `eta -> H_new -> u` ordering, Flather sign convention)
  - `lexiconIds: string[]` (clickable links straight into the embedded Lexicon)

---

## 5. `LexiconEntry` (`v1`) — Embedded Geophysics & Numerics Lexicon (`src/web-lab/src/contracts/lexicon.ts`)

```ts
export interface LexiconEntry {
  id: string;                      // e.g. "obc-flather", "var-eta", "eq-continuity", "algo-asselin"
  title: string;
  category: "equation" | "variable" | "algorithm" | "boundary_condition" | "diagnostic" | "secret_recipe";
  symbolLatex?: string;            // e.g. "\\eta(x,y,t)"
  units?: string;                  // e.g. "m", "m/s", "1/(m·s)"
  staggerLocation?: "T" | "U" | "V" | "W" | "scalar";
  summary: string;
  equationsLatex: string[];        // Display equations rendered with KaTeX
  numericalNotes: string[];        // Discrete stencil / stability / SHEL-specific notes
  codeRefs: string[];              // e.g. ["src/wasm-engine/src/obc.rs", "src/matlab/model_handles/ComputeOB_U.m"]
  relatedIds: string[];            // Cross-links inside Lexicon
  stencilPreset?: { property: StencilProperty; topology: TopologyClass; mask: number };
}
```
