# Handoff Brief — Stream 3: Telemetry & Observability Suite (Time Series, 2D WebGL2, 3D Three.js)

- **Wave**: Wave 1 (Concurrent with Streams 1, 2, 4)
- **Exclusive Owned Paths**: `src/web-lab/src/features/telemetry/*` (DO NOT edit `src/web-lab/src/contracts/*`, `src/web-lab/src/App.tsx`, or other `features/*` directories!)
- **Primary References**:
  - Architecture & ADRs: `docs/wasm-lab/ARCHITECTURE.md`
  - Frozen Contracts: `docs/wasm-lab/CONTRACTS.md` & `src/web-lab/src/contracts/{scenario,worker}.ts`
  - Synthetic Mock Worker (for standalone dev/testing): `src/web-lab/src/worker/mockWorkerClient.ts`

---

## Mission

Build a high-performance, 60 FPS **Telemetry & Observability Laboratory** in `src/web-lab/src/features/telemetry/` capable of streaming live fields and scalar diagnostics from any `SimWorkerClient` (starting with `MockSimWorkerClient`, seamlessly upgraded to Rust WASM in Stream 5) with synchronized **time-series plots**, **animated GPU 2D maps**, and **interactive 3D bathymetry + water surface visualization**.

---

## Required Sub-Modules (`src/web-lab/src/features/telemetry/`)

1. **`TelemetryLabWorkspace.tsx`** (default exported component mounted by `App.tsx` slot):
   - Receives `{ scenario, workerClient, onOpenLexicon(entryId), onEditScenario }`.
   - Layout:
     - **Top Simulation Control Bar**: Play / Pause / Step +1 / Step +10 / Reset / Steps-per-frame slider (`1–20`) / Timeline Scrubbing Replay Slider (ring buffer of recent frames) / Live readout pills (`Step`, `Sim Time`, `CFL`, `FPS`, `step ms`, `Wet %`, instability badge) + Export Snapshot (JSON / PNG) button.
     - **Flexible Multi-Viewport Grid** with layout switcher (`Split 2D + 3D + Telemetry`, `2D Focus`, `3D Focus`, `Telemetry Focus`).
2. **`colormaps.ts`**:
   - Scientific, perceptually uniform 256-entry RGBA lookup tables (`Float32`/`Uint8Array` GPU textures + CSS legend bars): `RdBu` (diverging for $\eta, \zeta, \text{div}, q$), `Viridis` / `Turbo` / `Thermal` (for $|\mathbf{u}|$, tracer $C$), `TopoBathy` (land greens/browns for $d < 0$, ocean blues for $d > 0$), `OkuboWeiss` (strain vs rotation diverging).
3. **`Map2DViewport.tsx`** (GPU WebGL2 + Canvas2D Overlay):
   - **WebGL2 Fragment Shader** rendering any `FieldKey` (`eta`, `H`, `d`, `speed`, `u_t`, `v_t`, `curl_t`, `divergence_t`, `strechrate_t`, `shearrate_t`, `okubo_weiss`, `pv_t`, `tracer`, `wet_mask`) via `R32F` texture upload (with automatic Canvas2D fallback if WebGL2 is unavailable in headless environments!).
   - Dynamic auto-range or symmetric zero-centered range (`±max`) + manual min/max lock + live colorbar with units & `?` Lexicon link.
   - **Interactive Canvas2D Overlay Layers** (individually toggleable):
     - Velocity **Quiver Arrows** (subsampled cleanly, scaled by speed)
     - **Animated Advected Streamline Particles** (300–1000 massless tracer particles advected over `(u_t, v_t)` with fading trails!)
     - **Bathymetry Contours** & **Dry/Land Hatching** (clearly distinguishes static land vs dynamically dry cells!)
     - **OBC Edge Badges & Sponge Zone Shading** along North/South/East/West borders
     - **Interactive Virtual Mooring Probes**: click to place/remove labeled tide-gauge pins (`P1`, `P2`, `P3`...) that stream live $\eta(t), u(t), v(t), C(t)$ into the time-series panel!
     - **Interactive 1D Cross-Section Slicer**: drag a line across the domain to display an inline live 1D transect chart of seabed $-d(s)$ vs free surface $\eta(s, t)$!
4. **`Surface3DViewport.tsx`** (Three.js Interactive 3D Scene):
   - OrbitControls (rotate, pan, zoom, reset camera, top-down / oblique presets).
   - **Bathymetry Seabed Mesh** ($z = -d(x, y)$ scaled nicely, colored by depth/terrain elevation with lighting so islands, seamounts, and beaches look crisp and legible).
   - **Live Displaced Water Surface Mesh** ($z = \eta(x, y, t) \cdot s_z$):
     - Configurable vertical exaggeration slider (`1×` to `5000×` since oceanic $\eta \sim 0.01\text{–}1\text{ m}$ over $100\text{ km}$ domains!).
     - Colorable by any active scalar field ($\eta$, $|\mathbf{u}|$, vorticity $\zeta$, PV $q$, tracer $C$) with optional translucent water alpha + wireframe toggle.
     - **Dry-Cell Clipping**: vertices where `wet_mask == 0` drop smoothly below the seabed or discard in fragment shader so dry beaches/islands emerge realistically through the water surface!
   - Proper WebGL resource disposal on unmount/resize.
5. **`TimeSeriesDashboard.tsx`** (**uPlot** 60 FPS Synchronized Charts):
   - Tabbed / stacked high-density scientific telemetry charts with synchronized hover cursor:
     1. **Energy Budget**: $E_k(t)$, $E_p(t)$, $E_t(t)$ + relative energy drift $\Delta E / E_0$
     2. **Mass, Tracer & Wetting**: Perturbed volume $\Delta V(t)$, Tracer mass $M_C(t)$, Wet cell fraction (%)
     3. **Vorticity & Stability**: Enstrophy, Squared Strain, Okubo–Weiss integral, Max $|\eta|$, Max $|\mathbf{u}|$, CFL
     4. **Virtual Mooring Probes**: Live $\eta(t)$, $|\mathbf{u}(t)|$, $C(t)$ for every probe pinned on the 2D map!
   - Every metric card has a `?` icon calling `onOpenLexicon(entryId)`.

---

## Acceptance Criteria & Verification

1. Export `TelemetryLabWorkspace` from `src/web-lab/src/features/telemetry/index.ts`.
2. Works smoothly out-of-the-box with `MockSimWorkerClient` (so Stream 3 can be tested end-to-end before Stream 1 finishes).
3. Add Vitest unit tests in `src/web-lab/src/features/telemetry/__tests__/telemetry.test.ts` verifying:
   - Colormap LUT generation & value-to-color mapping (including NaN/dry masking)
   - 1D cross-section transect sampling accuracy
   - Ring-buffer telemetry history windowing & probe sample recording
   - Graceful WebGL2 fallback behavior in non-GPU environments.
4. Run:
   ```bash
   cd src/web-lab
   npm run typecheck
   npm run test -- src/features/telemetry
   npm run build
   ```
   All exit `0`.
5. Update Stream 3 status to `DONE` in `docs/wasm-lab/PROGRAM_BOARD.md` and append a short entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
