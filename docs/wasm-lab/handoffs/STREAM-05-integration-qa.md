# Handoff Brief — Stream 5: WASM Worker Integration, End-to-End QA & Static Deployment

- **Wave**: Wave 2 (Starts ONLY after Streams 1, 2, 3, and 4 are all `DONE` in `docs/wasm-lab/PROGRAM_BOARD.md`)
- **Exclusive Owned Paths**: `src/web-lab/src/worker/sim.worker.ts`, `src/web-lab/src/worker/wasmWorkerClient.ts`, `src/web-lab/src/App.tsx`, `src/web-lab/src/state/*`, `src/web-lab/tests/e2e/*`
- **Primary References**:
  - `docs/wasm-lab/ARCHITECTURE.md`
  - `docs/wasm-lab/CONTRACTS.md`
  - `docs/wasm-lab/PROGRAM_BOARD.md`

---

## Mission

Wire the real compiled Rust WASM engine (`src/web-lab/src/wasm-pkg/`) into a dedicated Web Worker (`sim.worker.ts` + `wasmWorkerClient.ts`), connect all four workspaces (`Model Builder`, `Telemetry & 2D/3D Lab`, `Arakawa C-Grid Stencil Lab`, `Embedded Lexicon` + global `?` drawer) cleanly inside `App.tsx`, verify end-to-end physics & UI workflows in a real browser via Playwright, benchmark $128\times 128$ FPS throughput, and produce a production-ready static bundle.

---

## Required Tasks

1. **Real WASM Web Worker (`src/web-lab/src/worker/sim.worker.ts` & `wasmWorkerClient.ts`)**:
   - Load `src/web-lab/src/wasm-pkg/shel_wasm_engine.js` inside an ES-module Vite Web Worker.
   - Implement every `WorkerProtocol v1` message (`INIT`, `PLAY`, `PAUSE`, `STEP`, `SET_ACTIVE_FIELDS`, `SET_PROBES`, `EXPORT_SNAPSHOT`) using `pack_field_f32` + `Transferable` `Float32Array` buffers (zero copy across worker boundary).
   - Graceful fallback toggle in UI (`WASM Engine` vs `Mock`) and clean error reporting if a scenario blows up (NaN/CFL instability banner with 1-click "Return to Builder & Fix $\Delta t$").
2. **Full App Integration (`src/web-lab/src/App.tsx` & `src/web-lab/src/state/labStore.ts`)**:
   - Wire navigation tabs: `1. Model Builder` | `2. Live Lab & Telemetry` | `3. C-Grid Stencil Lab` | `4. Lexicon`.
   - Wire cross-workspace flows:
     - Builder **"Run in Laboratory →"** initializes WASM Worker with current `ScenarioConfig` and switches to Live Lab.
     - Stencil Lab **"Apply Method to Scenario & Run →"** patches `ScenarioConfig` and runs it live.
     - Any `?` button across Builder / Telemetry / Stencil Lab opens the slide-over `LexiconDrawer` at the exact entry; **"Inspect in Stencil Lab →"** from Builder or Lexicon jumps straight to that stencil topology!
   - URL hash scenario sharing (`#scenario=<base64-json>`).
3. **End-to-End Verification & Performance Profiling**:
   - Verify WASM runtime numerical parity in headless Node/Browser against `tests/golden_wasm/ic_g.json` (`<= 1e-12`).
   - Run Playwright E2E checks across all 4 workspaces:
     - Load `IC-G` preset → run 50 steps → verify non-zero energy, valid 2D WebGL canvas & 3D Three.js canvas render, no console/page errors.
     - Load Coastal Sloping Beach (wetting & drying) → run 50 steps → verify dry/wet mask changes and zero NaNs.
     - Open Stencil Lab → test Inner, Closed (NW corner, no-slip vs free-slip), Open (Flather E+S corner), and Dry-Wet topologies → verify SVG nodes & KaTeX equations render cleanly.
     - Open Lexicon & `?` contextual drawer → verify search and cross-links work.
   - Benchmark $128\times 128$ full-physics grid throughput (target `>= 60 steps/s` in Worker, `>= 55 FPS` UI).
4. **Production Static Build**:
   - `npm run build` in `src/web-lab/` produces a self-contained static `dist/` folder with `.wasm` bundled cleanly; verify with `npm run preview`.
5. **Final Program Sign-Off**:
   - Update `docs/wasm-lab/PROGRAM_BOARD.md` (all streams `DONE`) and append final milestone entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
