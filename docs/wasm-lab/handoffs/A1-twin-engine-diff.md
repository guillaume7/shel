# Handoff Brief — Stream `A1`: Twin-Engine Split-Screen A/B Diff Mode

- **Wave:** 3 (Numerical Algorithms Lab)
- **Git Branch:** `feat/a1-twin-diff` (branched from `develop` after Gate `C2`)
- **Language / Stack:** TypeScript, React 19, WebGL2 (reuse `WebGL2MapRenderer`), uPlot, Web Workers
- **Rust Changes Required:** **None** (100% frontend + dual `WasmWorkerClient` orchestration)
- **Exclusive Owned Paths:** `src/web-lab/src/features/twin-diff/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/*`, `src/web-lab/src/engine/wasmWorkerClient.ts`, `src/web-lab/src/features/telemetry/webgl2MapRenderer.ts`, `src/web-lab/src/features/telemetry/colormaps.ts`

---

## 1. Mission

Build a flagship **Twin-Engine Split-Screen A/B Comparison Workspace** where two synchronized `ShelEngine` Web Workers (**Model A** vs. **Model B**) march lock-step from identical $t = 0$ initial conditions while differing in **one chosen numerical algorithm, boundary condition, or physical switch**.

Users immediately *see* numerical dissipation, dispersion lag, boundary reflection artifacts, and geostrophic vs. non-rotating dynamics in three synchronized panels:
1. **Panel A (`φ_A`)** — 2D WebGL2 colormap of Model A
2. **Panel B (`φ_B`)** — 2D WebGL2 colormap of Model B (shared color scale lock toggle!)
3. **Panel Δ (`φ_A − φ_B`)** — Live diverging difference map + quantitative `L2`, `L∞`, and relative error readout + overlaid `TE_A` vs `TE_B` and `Enstrophy_A` vs `Enstrophy_B` uPlot time series!

---

## 2. Pedagogical Built-In A/B Duel Presets

Provide at least **6 curated one-click A/B duels** (plus a "Custom A vs B" diff editor where users can tweak any parameter on B relative to A):

1. **Time Integrator Duel:** `Leapfrog + Robert–Asselin (ν=0.1)` vs. `RK2 / Heun` (shows Robert–Asselin numerical damping vs. RK2 energy retention).
2. **Open Boundary Duel:** `4-Edge Flather Radiation` vs. `4-Edge Closed No-Slip` (or `GWE` vs. `Flather` — shows boundary reflection waves directly in `Δη`).
3. **Advection Scheme Duel:** `Centered Flux (2nd-order CTCS)` vs. `1st-Order Upwind` (shows upwind numerical diffusion smearing steep gradients).
4. **Viscosity Regime (Péclet) Duel:** `ν = 50 m²/s` (numerical-diffusion dominated) vs. `ν = 5000 m²/s` (physical-viscosity dominated, reproducing the SHEL thesis half-life study!).
5. **Coriolis Physics Duel:** `Rotating f-Plane (f = 1e-4 s⁻¹)` vs. `Non-Rotating (f = 0)` (shows the trapped geostrophic mound appearing purely in `η_A − η_B`!).
6. **Solver Family Duel** *(auto-enabled once `A3` lands)*: `C-Grid Leapfrog CTCS` vs. `Finite-Volume HLL` on a Dam-Break shock wave.

---

## 3. Architecture & Technical Requirements

1. **Lock-Step Dual-Worker Controller (`dualWorkerController.ts`):**
   - Instantiates two independent `WasmWorkerClient` instances (`clientA`, `clientB`).
   - Enforces step-lock synchronization: batches `STEP(k)` commands and only dispatches the next batch once both `A` and `B` return `FRAME` at matching `step` (prevents drift if one integrator is 20% slower than the other!).
   - Computes `diffField[i] = fieldA[i] - fieldB[i]` on wet cells (`mask === 1`), plus `l2Abs`, `l2Rel`, `lInf`, and `signedBias`.
   - Cleanly calls `dispose()` on both workers on unmount or scenario reset.
2. **Three-Panel Synchronized Viewport (`TwinDiffCanvasGrid.tsx`):**
   - Reuses `WebGL2MapRenderer` (from `features/telemetry/webgl2MapRenderer.ts`) with a shared **Scale-Lock** toggle so `A` and `B` share identical `[min, max]` color bounds while `Δ = A − B` uses a symmetric zero-centered diverging palette (`rdbu` / `coolwarm`).
   - Hovering any cell `(ix, iy)` displays synchronized cursor crosshair across all three panels with exact `A`, `B`, and `A − B` numeric readouts.
3. **Overlaid Telemetry Drift Chart (`TwinTelemetryChart.tsx`):**
   - uPlot chart showing `TE_A` (solid) vs `TE_B` (dashed), `KE_A` vs `KE_B`, and `L2(η_A − η_B)(t)` error growth over time.
4. **Extension Registration (`registerTwinDiff.ts`):**
   - Exports a clean `TwinDiffWorkspace` component and `registerTwinDiff()` helper compatible with `labExtensionRegistry.ts` (so Gate `INT` wires it in 1 line!).

---

## 4. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/twin-diff/__tests__/dualWorkerController.test.ts`:
  - Identical `A` and `B` scenarios produce **exact zero** difference (`lInf === 0`, `l2Abs === 0`) over 20 lock-step frames.
  - Diverging scenarios (`f = 1e-4` vs `f = 0`) produce monotonic nonzero `l2Abs` while maintaining exact `stepA === stepB` lock-step synchronization.
  - Worker disposal cleans up both workers with zero leaked listeners.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green (`49` existing + new A1 tests).
- [ ] Zero edits outside `src/web-lab/src/features/twin-diff/**`.
