# SHEL Numerical Laboratory — Multi-Session Concurrent Roadmap (Waves 3 & 4: `A1–A4` & `B1–B4`)

**Status:** Wave 3 (`C2` + `A1–A4`) & Wave 4 (`B1–B4` + Gate `INT`) **DONE** (`34/34` Rust, `175/175` Vitest, `10/10` CLI, `209.8 KB` gzipped WASM < `220 KB` budget) — shipped in `v2.2.0`!  
**Authority Branch:** `develop` (releases merge to `master` → Cloudflare Workers Production + GitHub Pages mirror)  
**Prerequisites:**
1. Wave 1–2 (`S0–S5`) complete (`8/8` Rust golden parity tests, `49/49` Vitest tests, dual-colormap 2D WebGL2 + 3D Three.js live).
2. **Recommended First — Wave 2.5 (`X0–X4`, Transversal AI-Native Agency):** [`WAVE2.5_AI_ROADMAP.md`](WAVE2.5_AI_ROADMAP.md) & [`CONTRACTS_AI.md`](CONTRACTS_AI.md). Landing Wave 2.5 first introduces `window.__SHEL_LAB__`, `labExtensionRegistry.ts`, the portable `shel-lab` Skill/CLI, the client-side Second Brain, and the BYOK AI Tutor so every `A1–A4` and `B1–B4` feature automatically registers AI handles and tutorial notes from day one!

---

## 1. Strategic Vision

Waves 1–2 transformed SHEL from a 2010 MATLAB thesis solver into a verified, browser-native **Rust/WASM Numerical Laboratory**.  
Waves 3 & 4 elevate SHEL into a two-pillar **interactive research & teaching platform**:

- **Wave 3 (`A1–A4`) — Numerical Algorithms Laboratory:** Lets students and numerical modellers *directly observe and compare* discretization errors, dispersion anisotropy, shock capturing, and exact PDE force balances side by side.
- **Wave 4 (`B1–B4`) — Geophysical Fluid Physics Sandbox:** Expands physical expressiveness to basin-scale $\beta$-plane western boundary currents, real coastal bathymetries, live mid-run storm/drifter experiments, and 2-layer baroclinic internal waves.

---

## 2. Concurrency & Dependency Architecture

To run **up to 8 parallel development sessions** with **zero merge conflicts**, work is structured around one lightweight contract-freeze gate (`C2`), strict **exclusive directory ownership**, and an additive extension registry.

```mermaid
flowchart TD
    C2["Gate C2: Freeze CONTRACTS_V2 + Extension Registry Hooks (1 short commit on develop)"]

    subgraph W3["Wave 3: Numerical Algorithms Lab (4 Concurrent Sessions)"]
        A1["A1: Twin-Engine Split-Screen Diff\n(feat/a1-twin-diff)"]
        A2["A2: von Neumann Dispersion Lab\n(feat/a2-dispersion-lab)"]
        A3["A3: Finite-Volume HLL/Rusanov Solver\n(feat/a3-fv-riemann)"]
        A4["A4: Live RHS Force-Balance Inspector\n(feat/a4-rhs-inspector)"]
    end

    subgraph W4["Wave 4: Geophysical Fluid Physics Sandbox (4 Concurrent Sessions)"]
        B1["B1: Beta-Plane Gyres & Kelvin Waves\n(feat/b1-gyres-kelvin)"]
        B2["B2: Real Bathymetry Importer + Tiles\n(feat/b2-bathy-import)"]
        B3["B3: Live Perturbations & Drifters\n(feat/b3-drifters-perturb)"]
        B4["B4: Two-Layer Baroclinic Mode\n(feat/b4-two-layer)"]
    end

    INT["Gate INT: Integration, WASM Rebuild, E2E QA & Release\n(WAVE3-INTEGRATION.md)"]

    C2 --> A1 & A2 & A3 & A4
    C2 --> B1 & B2 & B3 & B4
    A1 & A2 & A3 & A4 --> INT
    B1 & B2 & B3 & B4 --> INT
```

### Can All 8 Run Simultaneously?
**Yes!** After **Gate `C2`** lands on `develop`, every stream `A1–A4` and `B1–B4` branches from `develop` into its own isolated git branch/worktree:
- **Zero-Rust Streams (`A1`, `A2`, `B2`)**: Touch TypeScript/React only — never conflict with Rust builds or each other.
- **Additive Rust Streams (`A3`, `A4`, `B1`, `B3`, `B4`)**: Each writes its algorithm in its own dedicated Rust module file (`fv_riemann.rs`, `rhs_diagnostics.rs`, `forcing_presets.rs`, `drifters.rs` + `live_perturb.rs`, `two_layer.rs`) and exposes a pure Rust unit-test suite (`cargo test --release`), with thin 3–5 line dispatch stubs pre-reserved during `C2` so `lib.rs` and `stepper.rs` merge cleanly!
- **Recommended Phasing** (if running 4 sessions at a time for focused review):
  - **Batch 1 (Wave 3):** `A1` + `A2` + `A3` + `A4` concurrently → integrate & ship v2.1.
  - **Batch 2 (Wave 4):** `B1` + `B2` + `B3` + `B4` concurrently → integrate & ship v2.2.
  - *(Or launch all 8 concurrently in a single swarm / worktree batch if maximum throughput is desired!)*

---

## 3. Exclusive Directory & Branch Ownership Matrix

No stream may edit files owned by another stream. Shared contract files (`contracts/*.ts`, `config.rs`, `lib.rs` dispatch table, `App.tsx` tab shell) are **frozen in Gate `C2`** and updated only during **Gate `INT`**.

| Stream | Git Branch | Exclusive Owned Paths | Rust? | Handoff Brief |
|--------|------------|-----------------------|-------|---------------|
| **Gate `C2`** | `feat/v2-contracts` → `develop` | `src/web-lab/src/contracts/*`, `src/wasm-engine/src/config.rs`, `src/web-lab/src/app/labExtensionRegistry.ts` | Stubs | [`CONTRACTS_V2.md`](CONTRACTS_V2.md) |
| **`A1`** | `feat/a1-twin-diff` | `src/web-lab/src/features/twin-diff/**` | No | [`handoffs/A1-twin-engine-diff.md`](handoffs/A1-twin-engine-diff.md) |
| **`A2`** | `feat/a2-dispersion-lab` | `src/web-lab/src/features/dispersion-lab/**` | No | [`handoffs/A2-spectral-dispersion-lab.md`](handoffs/A2-spectral-dispersion-lab.md) |
| **`A3`** | `feat/a3-fv-riemann` | `src/wasm-engine/src/fv_riemann.rs`, `src/wasm-engine/tests/fv_riemann_tests.rs`, `src/web-lab/src/features/fv-controls/**` | Yes | [`handoffs/A3-finite-volume-riemann.md`](handoffs/A3-finite-volume-riemann.md) |
| **`A4`** | `feat/a4-rhs-inspector` | `src/wasm-engine/src/rhs_diagnostics.rs`, `src/wasm-engine/tests/rhs_balance_tests.rs`, `src/web-lab/src/features/rhs-inspector/**` | Yes | [`handoffs/A4-live-rhs-force-balance.md`](handoffs/A4-live-rhs-force-balance.md) |
| **`B1`** | `feat/b1-gyres-kelvin` | `src/wasm-engine/src/forcing_presets.rs`, `src/wasm-engine/tests/gfd_gyre_kelvin_tests.rs`, `src/web-lab/src/features/presets-gfd/**` | Yes | [`handoffs/B1-rossby-kelvin-gyres.md`](handoffs/B1-rossby-kelvin-gyres.md) |
| **`B2`** | `feat/b2-bathy-import` | `src/web-lab/src/features/bathy-import/**`, `src/web-lab/public/samples/bathymetry/**` | No | [`handoffs/B2-real-bathymetry-import.md`](handoffs/B2-real-bathymetry-import.md) |
| **`B3`** | `feat/b3-drifters-perturb` | `src/wasm-engine/src/drifters.rs`, `src/wasm-engine/src/live_perturb.rs`, `src/wasm-engine/tests/drifter_perturb_tests.rs`, `src/web-lab/src/features/drifters-perturb/**` | Yes | [`handoffs/B3-live-perturbation-drifters.md`](handoffs/B3-live-perturbation-drifters.md) |
| **`B4`** | `feat/b4-two-layer` | `src/wasm-engine/src/two_layer.rs`, `src/wasm-engine/tests/two_layer_tests.rs`, `src/web-lab/src/features/baroclinic/**` | Yes | [`handoffs/B4-two-layer-baroclinic.md`](handoffs/B4-two-layer-baroclinic.md) |
| **Gate `INT`** | `feat/wave34-integration` → `develop` → `master` | `src/wasm-engine/src/lib.rs`, `stepper.rs`, `src/web-lab/src/App.tsx`, `src/web-lab/src/worker/sim.worker.ts`, `src/web-lab/src/worker/wasmWorkerClient.ts` | Build | [`handoffs/WAVE3-INTEGRATION.md`](handoffs/WAVE3-INTEGRATION.md) |

---

## 4. Non-Negotiable Quality & Calibration Invariants

Every single stream MUST verify these invariants before marking itself ready for integration:

1. **Zero Regression on Classical SHEL Parity:** All 8 existing Rust native tests (`cargo test --release`, golden Octave parity `<= 8.7e-15`, wetting-drying mass drift `<= 1e-13`) MUST continue to pass unmodified.
2. **Strict `v1` Backwards Compatibility:** Existing `#scenario=` URLs (`schemaVersion: 'shel-scenario/v1'`) MUST deserialize and run identically without migration errors.
3. **Pure-Rust + TypeScript Verification:**
   - Rust streams: `export PATH="$HOME/.cargo/bin:$PATH" && cd src/wasm-engine && cargo test --release` (zero warnings under `cargo clippy --all-targets` if available).
   - Frontend streams: `cd src/web-lab && npm run typecheck && npm run test` (all existing `49+` Vitest tests plus new stream-specific unit/render tests green).
4. **WASM Binary Budget:** Total gzipped `.wasm` payload MUST stay **< 220 KB** after all 5 Rust streams (`A3`, `A4`, `B1`, `B3`, `B4`) merge (currently `122 KB`).
5. **60 FPS Browser Responsiveness:** Zero main-thread numerical loops; all heavy PDE stepping, drifter RK4 advection, and RHS diagnostics run inside the Web Worker with transferable `Float32Array` buffers.
6. **Telemetry Hygiene:** Any new preset or workspace tab emits clean PostHog events via `src/web-lab/src/telemetry/analytics.ts` (zero PII, zero grid-array dumps).

---

## 5. How to Launch Concurrent Sessions

### Option A — Git Worktrees (Local Multi-Agent or Human + Agent Sessions)
After Gate `C2` is merged to `develop`, spin up isolated worktrees sharing `.git` storage:

```bash
# Example: launch Wave 3 (A1-A4) concurrently
git worktree add ../shel-a1 -b feat/a1-twin-diff develop
git worktree add ../shel-a2 -b feat/a2-dispersion-lab develop
git worktree add ../shel-a3 -b feat/a3-fv-riemann develop
git worktree add ../shel-a4 -b feat/a4-rhs-inspector develop

# Example: launch Wave 4 (B1-B4) concurrently
git worktree add ../shel-b1 -b feat/b1-gyres-kelvin develop
git worktree add ../shel-b2 -b feat/b2-bathy-import develop
git worktree add ../shel-b3 -b feat/b3-drifters-perturb develop
git worktree add ../shel-b4 -b feat/b4-two-layer develop
```

Give each session its exact handoff file (e.g., *"Read `docs/wasm-lab/CONTRACTS_V2.md` and `docs/wasm-lab/handoffs/A1-twin-engine-diff.md`, then implement and verify all acceptance criteria inside your owned directory"*).

### Option B — Native Multi-Agent Orchestration (`/swarm` or Parallel Subagents)
A coordinator session can execute Gate `C2` first, then spawn 4 workers (`A1–A4`) with `workspace: "share"` (followed by `B1–B4`, or all 8 in parallel), and finish with `WAVE3-INTEGRATION.md`.

---

## 6. Program Status Tracker

| Gate / Stream | Title | Status | Branch | Tests |
|---------------|-------|--------|--------|-------|
| `C2` | Freeze `CONTRACTS_V2` & Extension Registry | `READY` | `feat/v2-contracts` | Contract + `v1` compat |
| `A1` | Twin-Engine Split-Screen A/B Diff Mode | `PLANNED` | `feat/a1-twin-diff` | Sync diff + drift Vitest |
| `A2` | von Neumann Stability & Dispersion Lab | `PLANNED` | `feat/a2-dispersion-lab` | Analytical A/B/C/D parity |
| `A3` | Finite-Volume Godunov (`HLL` / `Rusanov`) | `PLANNED` | `feat/a3-fv-riemann` | Lake-at-rest + Ritter dam-break |
| `A4` | Live Step-by-Step RHS Force-Balance Inspector | `PLANNED` | `feat/a4-rhs-inspector` | Sum-of-RHS == `d(Hu)/dt` |
| `B1` | $\beta$-Plane Gyres & Coastal Kelvin Waves | `PLANNED` | `feat/b1-gyres-kelvin` | Stommel asymmetry + Kelvin $c=\sqrt{gH}$ |
| `B2` | Real-World Bathymetry Importer + Shelf Tiles | `PLANNED` | `feat/b2-bathy-import` | `.asc`/`.png`/`.csv` parser tests |
| `B3` | Live Perturbations (Storm/Pulse) & Drifters | `PLANNED` | `feat/b3-drifters-perturb` | Solid-body RK4 orbit + pulse mass |
| `B4` | Two-Layer Reduced-Gravity Baroclinic Mode | `PLANNED` | `feat/b4-two-layer` | Internal wave $c_1=\sqrt{g' h_1 h_2/(h_1+h_2)}$ |
| `INT` | Wave 3 & 4 Integration, QA & Production Ship | `PLANNED` | `feat/wave34-integration` | Full Rust + Vitest + Live Deploy |
