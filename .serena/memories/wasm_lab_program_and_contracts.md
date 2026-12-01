# SHEL WASM Numerical Lab — Program & Frozen Contracts

- **Control Plane Docs**:
  - `docs/wasm-lab/ARCHITECTURE.md` (ADRs 001–005, memory/Worker architecture)
  - `docs/wasm-lab/CONTRACTS.md` (Frozen v1 contracts: `ScenarioConfig`, `WasmEngineABI`, `WorkerProtocol`, `StencilSpec`, `LexiconEntry`)
  - `docs/wasm-lab/PROGRAM_BOARD.md` (Live multi-session status tracker & file ownership rules)
  - `docs/wasm-lab/handoffs/STREAM-01..05.md` (Self-contained session handoffs)
- **Frozen Shared Paths** (never broken by Wave 1 streams):
  - `src/web-lab/src/contracts/{scenario,worker,stencils,lexicon,index}.ts`
  - `src/wasm-engine/src/{config,lib}.rs` (`ShelEngine` `wasm-bindgen` ABI)
  - `tests/golden_wasm/{manifest,ic_b,ic_g,c_su,t_ft}.json`
- **Stream Ownership**:
  - S1 (`src/wasm-engine/src/*`, `tests/*`): Rust WASM SWE solver + wetting/drying (`L2_rel <= 1e-12` vs golden fixtures).
  - S2 (`src/web-lab/src/features/builder/*`): Model Builder Construction Kit (8 presets, bathymetry sculptor, CFL guard, 4-side OBC compass, dry-wet kit).
  - S3 (`src/web-lab/src/features/telemetry/*`): uPlot 60fps time series + mooring probes, WebGL2 2D maps + quivers/streamlines/slicer, Three.js 3D displaced surface + exposed seabed.
  - S4 (`src/web-lab/src/features/{lexicon,stencil-lab}/*`): Embedded KaTeX Lexicon (+ `?` drawer) + 2D Arakawa C-Grid Stencil Lab covering all 4 properties × (inner + 15 closed × 2 slip + 15 open × 5 BC + dry-wet).
  - S5 (`src/web-lab/src/worker/sim.worker.ts`, `App.tsx`, `tests/e2e/*`): Real WASM Worker integration + Playwright E2E + static bundle.
- **Related memories**: `mem:architecture_and_authority`, `mem:obc_secret_recipes_and_invariants`
