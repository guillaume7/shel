# Handoff Brief — Gate `INT`: Wave 3 & Wave 4 Integration, WASM Build, E2E QA & Production Release

- **Wave:** Integration & Release Gate (runs after `A1–A4` for v2.1, and/or after `B1–B4` for v2.2)
- **Git Branch:** `feat/wave34-integration` → merge to `develop` → merge to `master`
- **Owned Shared Wiring Files:**
  - `src/wasm-engine/src/lib.rs`, `src/wasm-engine/src/stepper.rs`, `src/wasm-engine/src/momentum.rs`, `src/wasm-engine/src/ic.rs`
  - `src/web-lab/src/app/App.tsx`, `src/web-lab/src/engine/sim.worker.ts`, `src/web-lab/src/engine/wasmWorkerClient.ts`
  - `src/web-lab/src/wasm-pkg/` (rebuilt via `wasm-pack`)

---

## 1. Mission

Merge all completed concurrent stream branches (`A1–A4`, `B1–B4`) cleanly onto `develop`, connect each module's thin dispatch hook inside `lib.rs` / `stepper.rs` and `labExtensionRegistry.ts`, rebuild the release WebAssembly bundle, execute full automated & visual verification, and ship to **Cloudflare Workers Production** + **GitHub Pages**.

---

## 2. Deterministic Merge & Wiring Order

1. **Verify Gate `C2` (`CONTRACTS_V2`) is already on `develop`.**
2. **Merge Rust Streams First** (zero overlapping source files):
   - `A3` (`fv_riemann.rs`) → dispatch in `stepper.rs` when `integrator` is `FvRusanov | FvHll`.
   - `A4` (`rhs_diagnostics.rs`) → attach `RhsDiagnosticsBuffers` to `ShelEngine`, wire field IDs `20..=33` in `copy_field_f32`.
   - `B1` (`forcing_presets.rs`) → route `wind_stress_u_at/v_at` in `momentum.rs` and Kelvin presets in `ic.rs`.
   - `B3` (`drifters.rs`, `live_perturb.rs`) → expose `#[wasm_bindgen]` live perturbation & drifter methods in `lib.rs`, tick drifters & cyclone inside `step_once`.
   - `B4` (`two_layer.rs`) → attach `Option<TwoLayerState>` to `ShelEngine`, wire field IDs `40..=47` in `copy_field_f32` and `baroclinic_telemetry_json()`.
3. **Run Full Rust Test Gate & Build Release WASM:**
   ```bash
   export PATH="$HOME/.cargo/bin:$PATH"
   cd src/wasm-engine
   cargo test --release
   wasm-pack build --target web --release --out-dir ../web-lab/src/wasm-pkg
   gzip -c ../web-lab/src/wasm-pkg/shel_wasm_engine_bg.wasm | wc -c   # MUST be < 225280 bytes (220 KB)
   ```
4. **Merge Frontend Streams** (zero overlapping feature directories):
   - `A1` (`features/twin-diff/`), `A2` (`features/dispersion-lab/`), `A3` (`features/fv-controls/`), `A4` (`features/rhs-inspector/`), `B1` (`features/presets-gfd/`), `B2` (`features/bathy-import/`), `B3` (`features/drifters-perturb/`), `B4` (`features/baroclinic/`).
5. **Wire `sim.worker.ts`, `wasmWorkerClient.ts`, and `App.tsx`:**
   - Forward `WorkerCommandV2` commands (`INJECT_PERTURBATION`, `SPAWN_DRIFTERS`, `CLEAR_DRIFTERS`, `SET_RHS_ENABLED`) to `ShelEngine`.
   - Include `drifters` & `baroclinicEnergy` in `FrameEvent` when active.
   - Register all stream tabs, drawers, presets, and bathymetry tools in `src/web-lab/src/app/registerExtensions.ts` imported once by `App.tsx`.
6. **Add PostHog Event Tracking (`analytics.ts`)** for new tabs (`twin_diff`, `dispersion_lab`), presets (`B1`, `A3`, `B4`), bathymetry imports (`B2`), and live perturbations (`B3`).

---

## 3. Release Verification Checklist

- [ ] **Rust Golden Parity:** All 8 original SHEL tests (`IC-B`, `IC-G`, `D-OB`, `C-SU`, `T-FT`, wet/dry) pass with **identical `<= 8.7e-15`** residuals.
- [ ] **New Rust Physics Tests:** `fv_riemann_tests`, `rhs_balance_tests`, `gfd_gyre_kelvin_tests`, `drifter_perturb_tests`, `two_layer_tests` all 100% green under `cargo test --release`.
- [ ] **Frontend Build & Tests:**
  ```bash
  cd src/web-lab
  npm run typecheck
  npm run test
  npm run build
  ```
- [ ] **WASM Payload Budget:** Gzipped `.wasm` `< 220 KB`.
- [ ] **Headless Browser Smoke:** Launch `vite preview`, verify zero console errors across all workspace tabs (Model Builder, Live Lab, C-Grid Stencil Lab, Twin Diff, Dispersion Lab) and verify `#scenario=` v1 URL backwards compatibility!
- [ ] **Docs & Release Propagation:**
  - Update `README.md`, `docs/USER_GUIDE.md`, and `docs/wasm-lab/WAVE3_ROADMAP.md` statuses to `DONE`.
  - Commit on `develop`, merge cleanly into `master`, push `origin develop master`, and confirm both Cloudflare Workers Production and GitHub Pages deploy HTTP 200.
