# SHEL Numerical Laboratory (WASM) — System Architecture

- **Program ID**: `shel-wasm-lab`
- **Created**: 2026-12-01
- **Status**: `ACTIVE — Stream 0 (Foundation)`
- **Target Audience**: Physical oceanographers, geophysical fluid dynamics (GFD) modellers, and students exploring 2D barotropic shallow-water dynamics and Arakawa C-grid numerical methods.
- **Deployment Target**: 100% client-side static web application (zero backend server required; deployable to GitHub Pages, Cloudflare Pages, or local `vite preview`).

---

## 1. Architectural Overview

```mermaid
flowchart TB
  subgraph UI["Browser Main Thread — src/web-lab/ (React 19 + TypeScript + Vite)"]
    AppShell["App Shell & Workspace Router\n(Builder | Lab & Telemetry | Stencil Kit | Lexicon)"]
    Builder["Stream 2: Model Builder Kit\n• Bathymetry Sculptor & Presets\n• η₀ / u₀ / Geostrophic IC\n• Physics, Forcing & CFL Guard\n• 4-Side OBC Kit & Dry-Wet Kit"]
    Telemetry["Stream 3: Telemetry & Observability\n• uPlot 60fps Time Series + Mooring Probes\n• WebGL2 2D Maps + Quivers + Streamlines + Slicer\n• Three.js 3D Surface + Exposed Seabed"]
    StencilLab["Stream 4: Numerical Method Builder & Stencil Lab\n• 2D Arakawa C-Grid Interactive SVG/Canvas\n• Inner / 15 Closed / 15 Open / Dry-Wet Topologies\n• Live KaTeX Discrete Stencil & Method Assembler"]
    Lexicon["Stream 4: Embedded GFD & Numerics Lexicon\n• Searchable Equations, Variables, Algorithms\n• Contextual '?' Drawer Everywhere in UI"]
    Contracts["Stream 0: Frozen Shared Contracts\nsrc/web-lab/src/contracts/"]
  end

  subgraph Worker["Dedicated Web Worker (Off-Main-Thread Simulation)"]
    SimWorker["Simulation Worker Bridge\n(WorkerProtocol v1 + Ring Buffer + Mock Fallback)"]
    WasmEngine["Stream 1: Rust WASM Engine\nsrc/wasm-engine/ (wasm32 + wasm-bindgen + SIMD128)\n• Conservative C-Grid Leapfrog + Asselin\n• Canonical SHEL OBCs (GWE/Flather/Neumann/Tan/Sponge)\n• Mass-Conserving Wetting & Drying\n• Upwind Adaptive-dttr Tracer + Diagnostics"]
  end

  subgraph Ref["Calibrated Ground Truth"]
    Golden["Frozen Golden Fixtures\ntests/golden_wasm/{ic_b,ic_g,c_su,t_ft}.json\n(Octave ↔ Python calibrated to 1e-15)"]
  end

  AppShell --> Builder & Telemetry & StencilLab & Lexicon
  Builder & Telemetry & StencilLab --> Contracts
  Builder -- "ScenarioConfig v1" --> SimWorker
  StencilLab -- "Send Method Recipe to Lab" --> Builder
  SimWorker -- "Zero-Copy Float64Array Views" --> WasmEngine
  SimWorker -- "Transferable FramePackets\n(Fields + Scalars + Probes)" --> Telemetry
  Golden -. "cargo test & wasm-bindgen-test\nL2_rel <= 1e-12" .-> WasmEngine
```

---

## 2. Key Architecture Decision Records (ADRs)

### ADR-001: Rust (`wasm32-unknown-unknown` + `wasm-bindgen`) for the Numerical Engine
- **Decision**: Implement the SWE core in Rust (`src/wasm-engine/`), compiled to `wasm32-unknown-unknown` via `wasm-pack --target web`.
- **Rationale**:
  - **Zero GC pauses**: Tight Arakawa C-grid double-precision (`f64`) stencil loops run deterministically at 60 FPS inside a Web Worker with pre-allocated scratch buffers (zero heap allocation per step).
  - **Tiny payload**: ~80–150 KB gzipped `.wasm` (vs ~2–4 MB for Go `GOOS=js`).
  - **Zero-copy linear memory views**: WASM exports raw `*const f64` pointers & lengths into linear memory; the Worker wraps them in `Float64Array` without copying until shipping transferable frames to the UI thread.
  - **IEEE-754 parity & native CI speed**: `cargo test` validates the exact same Rust crate natively against frozen Octave/Python golden fixtures (`L2_rel <= 1e-12`) in milliseconds before packaging to WASM.
  - **Optional WASM SIMD128**: `-C target-feature=+simd128` enables `f64x2` auto-vectorization on all modern browsers (Chrome, Firefox, Safari 16.4+).

### ADR-002: Dedicated Web Worker + Transferable Binary Frame Streaming
- **Decision**: Run `shel-wasm-engine` exclusively inside a dedicated ES-module Web Worker (`src/web-lab/src/worker/sim.worker.ts`), communicating via `WorkerProtocol v1` with `Transferable` `Float32Array` visualization buffers (preserving full `f64` precision inside WASM while halving IPC bandwidth and feeding WebGL2/Three.js `Float32` textures directly).
- **Rationale**: Keeps the UI main thread permanently free for 60 FPS WebGL2/Three.js rendering, uPlot scrolling, and interactive probe placement, and avoids requiring `COOP`/`COEP` headers for `SharedArrayBuffer` (ensuring effortless static hosting on GitHub Pages / Cloudflare Pages).
- **Parallel Development Enabler**: Stream 0 provides a `MockSimWorkerClient` implementing the exact `SimWorkerClient` interface with analytic synthetic wave/eddy/tracer fields so Streams 2 and 3 can develop and test at full fidelity before Stream 1 finishes.

### ADR-003: Canonical SHEL Physics Core + Opt-in Wetting & Drying Extension
- **Decision**:
  1. **Canonical SHEL Mode (`wetting_drying.enabled = false`)**: Implements the exact calibrated 2010 MATLAB / Python SHEL physics (`ComputeLeapfrog`, `ComputeContinuity` with open-boundary `RHSeta == 0`, `ComputeSpaceU_CS` un-averaged cross-stream `H_old` viscosity & masked flux advection, `ComputeOB_U` with `eta -> refresh H_new -> momentum`, `radiatelevel` / `gwe_flather` / `gwe_neumann` / `radiatetan` / `sponge`, `windstress` piecewise $C_d$, `bottomstress` log-law + non-reversal limiter, `ComputeTracer_FT` with running `(u_a, v_a)` and adaptive `dttr`, `FieldDiagnostics` & `PV`). Must match frozen Octave/Python golden fixtures to `L2_rel <= 1e-12`.
  2. **Dynamic Wetting & Drying Mode (`wetting_drying.enabled = true`)**: Extends SHEL for coastal inundation, shoaling waves, and tidal flats using a **mass-conserving thin-film face-gating scheme** (Warner/Uchiyama ROMS-style):
     - Dry threshold $H_{\text{dry}}$ (default `0.05 m`, configurable `0.005–0.5 m`).
     - A T-cell is wet iff $H_{i,j} > H_{\text{dry}}$ (and static mask permits inundation).
     - On every U-face between cells $(j, i-1)$ and $(j, i)$:
       - If **both** neighbors are dry ($H_L \le H_{\text{dry}}$ and $H_R \le H_{\text{dry}}$): face is dry (`wet_u = 0`, $u = 0$).
       - If **left** is dry and **right** is wet: allow flux **only** if right water level exceeds left bed elevation ($\eta_R > -d_L + H_{\text{dry}}$) and flux is directed toward the dry cell ($u < 0$); otherwise block outflow from dry cell (`wet_u = 0`, $u = 0$). Symmetric rule for right-dry / left-wet and for V-faces.
     - Clamping guard: $H = \max(H, H_{\min})$ with conservative flux limiting if a step would drain a cell below $0$, preserving non-negative depth and global volume conservation.
     - Optional thin-film bottom drag enhancement (`H < H_ramp`) to damp spurious bore oscillations on dry-wet fronts.

### ADR-004: Single Source of Truth for Stencil Specifications & Lexicon
- **Decision**: Define a typed, machine-readable **`StencilSpecRegistry`** (`src/web-lab/src/contracts/stencils.ts`) and **`LexiconRegistry`** (`src/web-lab/src/contracts/lexicon.ts`).
- **Rationale**: Every discrete operator in the 2D Arakawa C-Grid Stencil Lab (water-level continuity, momentum `u`/`v` sub-terms, tracer upwind/diffusion) and every cell topology (`inner`, all 15 `closed` N/S/W/E bitmasks × `{no-slip, free-slip}`, all 15 `open` N/S/W/E bitmasks × `{radiative, flather, neumann, radiatetan, sponge}`, plus `dry-wet` transitions) is generated programmatically from the exact same topological rules and index/sign conventions used by the Rust solver — guaranteeing **zero drift** between equations, visual stencils, lexicon entries, and running code.

### ADR-005: Frontend Visualization Stack (`src/web-lab/`)
- **Framework**: React 19 + TypeScript 5 + Vite 6 + Tailwind CSS v4 (dark geophysical laboratory theme — deep ocean slate palette, crisp monospace readouts, high-contrast scientific colormaps: Viridis, RdBu diverging, Thermal, Bathymetry topo-bathy).
- **Time-Series Telemetry**: **uPlot** — canvas-based, handles 10,000+ points at 60 FPS with synchronized crosshairs across energy, mass, CFL, and virtual mooring probes.
- **Animated 2D Maps**: Custom **WebGL2 fragment-shader renderer** (`Float32` R32F texture upload + GPU colormap LUT + contour lines + dry/land hatch) overlaid with a crisp **Canvas2D HUD layer** (velocity quivers, animated advected streamlines, OBC edge badges, sponge shading, interactive cross-section line, clickable mooring probe pins).
- **3D Interactive Visuals**: **Three.js** (`WebGLRenderer` + `OrbitControls`) with two synchronized displaced `BufferGeometry` meshes:
  1. Bathymetry seabed mesh $z = -d(x, y)$ with elevation shading & dry-exposure lighting.
  2. Live water surface mesh $z = \eta(x, y, t) \cdot s_z$ (vertical exaggeration $s_z$) with custom vertex/fragment shaders (colorable by $\eta$, $|\mathbf{u}|$, vorticity $\zeta$, PV $q$, or tracer $C$, automatically discarding/clipping dry cells where $H \le H_{\text{dry}}$ so exposed islands and beaches emerge cleanly through the water surface!).
- **Math Typography**: **KaTeX** (`katex`) for instant, synchronous LaTeX rendering of all PDEs, discrete stencils, and lexicon definitions.

---

## 3. Repository Directory & Stream Ownership Map

Strict directory ownership guarantees **zero merge conflicts** across concurrent Wave 1 sessions:

```text
shel/
├── docs/wasm-lab/                      # Program Control Plane (Coordinator / Stream 0)
│   ├── ARCHITECTURE.md                 # This document
│   ├── CONTRACTS.md                    # Frozen cross-stream schemas & ABIs
│   ├── PROGRAM_BOARD.md                # Live multi-session tracker & gates
│   └── handoffs/
│       ├── STREAM-01-wasm-engine.md
│       ├── STREAM-02-model-builder.md
│       ├── STREAM-03-telemetry-viz.md
│       ├── STREAM-04-lexicon-stencil-lab.md
│       └── STREAM-05-integration-qa.md
├── tests/golden_wasm/                  # Frozen Octave/Python parity fixtures (Stream 0)
│   ├── manifest.json
│   ├── ic_b.json
│   ├── ic_g.json
│   ├── c_su.json
│   └── t_ft.json
├── src/wasm-engine/                    # OWNED BY STREAM 1 (Rust WASM Engine)
│   ├── Cargo.toml
│   └── src/
│       ├── lib.rs                      # wasm-bindgen ABI (frozen contract)
│       ├── config.rs                   # ScenarioConfig serde structs
│       ├── grid.rs                     # Arakawa C-grid & masks
│       ├── ic.rs                       # Bathymetry, eta0, geostrophic, tracer ICs
│       ├── continuity.rs               # ComputeContinuity (+ open-side zeroing)
│       ├── momentum.rs                 # PG, advection, viscosity, Coriolis, wind, bottom
│       ├── obc.rs                      # GWE radiative, Flather, Neumann, radiatetan, sponge
│       ├── wetdry.rs                   # Mass-conserving wetting & drying
│       ├── tracer.rs                   # ComputeTracer_FT + adaptive dttr + running u_a,v_a
│       ├── diagnostics.rs              # Field diagnostics, PV, MATLAB scalars
│       └── stepper.rs                  # Leapfrog + Asselin + RK2 option
└── src/web-lab/                        # Frontend SPA (Vite + React + TS + Tailwind)
    ├── package.json                    # Shared deps (Stream 0; Wave 1 adds only if noted)
    ├── vite.config.ts
    └── src/
        ├── contracts/                  # FROZEN BY STREAM 0 (read-only for Wave 1!)
        │   ├── scenario.ts             # ScenarioConfig v1 + presets metadata
        │   ├── worker.ts               # WorkerProtocol v1 + SimWorkerClient interface
        │   ├── stencils.ts             # StencilSpec v1 types & boundary bitmask helpers
        │   ├── lexicon.ts              # LexiconEntry v1 types & cross-link IDs
        │   └── index.ts
        ├── worker/                     # Stream 0 mock -> Stream 5 wires real WASM
        │   ├── mockWorkerClient.ts     # Analytic wave/eddy/tracer mock for Streams 2 & 3
        │   └── wasmWorkerClient.ts     # Real Web Worker bridge (wired in Stream 5)
        ├── state/                      # Stream 0 store shell -> Stream 5 final wiring
        │   └── labStore.ts             # React context / Zustand-free lightweight store
        ├── components/                 # Stream 0 shared UI primitives (Layout, Tabs, Drawer)
        ├── features/
        │   ├── builder/                # OWNED BY STREAM 2 (Model Builder Construction Kit)
        │   ├── telemetry/              # OWNED BY STREAM 3 (Time Series, 2D WebGL, 3D Three.js)
        │   ├── lexicon/                # OWNED BY STREAM 4 (Embedded GFD Lexicon + '?' Drawer)
        │   └── stencil-lab/            # OWNED BY STREAM 4 (2D C-Grid Stencil Explorer + Method Kit)
        └── App.tsx                     # Shell router (Stream 0 stub -> Stream 5 full integration)
```

---

## 4. Performance Targets & Quality Gates

| Metric | Target | Verified By |
|---|---|---|
| Numerical parity vs Octave (`IC-B`, `IC-G`, `C-SU`, `T-FT`, `DIAG`, `PV`) | `L2_rel <= 1e-12` | Stream 1 (`cargo test` + Node WASM test) |
| Wetting & drying mass conservation (sloping beach run-up) | Relative volume drift `<= 1e-12`, zero `H < 0` | Stream 1 (`cargo test`) |
| Simulation throughput ($128 \times 128$ grid, full physics + tracer + diagnostics) | `>= 60` steps/sec in Chromium WASM Worker | Stream 5 benchmark |
| 2D WebGL2 + 3D Three.js + uPlot rendering | `>= 55 FPS` live animation, `< 16 ms` main-thread frame time | Stream 5 Playwright profiling |
| Stencil Lab completeness | 100% coverage of `{eta, u, v, tracer}` × `{inner, 15 closed bitmasks, 15 open bitmasks, dry-wet}` | Stream 4 unit + visual tests |
| Lexicon completeness | Every PDE, variable, OBC, and solver option documented with KaTeX & deep-linked | Stream 4 + Stream 5 E2E |
| WASM bundle size (release, `opt-level = 3`, `wasm-opt -O3`) | `< 250 KB` gzipped | Stream 1 + Stream 5 build |
