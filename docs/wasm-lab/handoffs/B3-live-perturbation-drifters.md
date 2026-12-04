# Handoff Brief — Stream `B3`: Interactive Live Perturbations (Wave/Cyclone/Dye) & Lagrangian Drifters

- **Wave:** 4 (Geophysical Fluid Physics Sandbox)
- **Git Branch:** `feat/b3-drifters-perturb` (branched from `develop` after Gate `C2`)
- **Language / Stack:** Rust (`f64` live perturbation + RK4 drifter integrator) + TypeScript / React 19 / Canvas2D overlay
- **Exclusive Owned Paths:**
  - `src/wasm-engine/src/drifters.rs`
  - `src/wasm-engine/src/live_perturb.rs`
  - `src/wasm-engine/tests/drifter_perturb_tests.rs`
  - `src/web-lab/src/features/drifters-perturb/**`
- **Read-Only Dependencies:** `src/wasm-engine/src/grid.rs`, `diagnostics.rs`, `config.rs`, `src/web-lab/src/contracts/worker.ts`

---

## 1. Mission

Transform SHEL's Live Lab from a passive movie player into a **tactile, interactive ocean tank** where users can poke, stir, and seed the fluid **mid-simulation without resetting**:

1. **Click-to-Drop Wave Pulse:** Click anywhere on the 2D map to drop a Gaussian surface elevation pulse (or depression) right into the live run — watch concentric ripples interfere with existing eddies and refract over bathymetry!
2. **Click-to-Inject Dye Plume & Continuous Upstream Dye Emitter:** Drop one-shot passive tracer dye blobs into live currents OR place a **continuous point/vertical-line dye emitter** (`dyeEmitters` in `CONTRACTS_V2.md`, e.g. right upstream of a cylindrical island!) that replenishes tracer every step so freshly shed von Kármán eddies are continuously dyed into classic streaklines!
3. **Interactive Moving Tropical Cyclone (Holland Vortex):** Drag or launch a moving cyclone across the basin! Applies both an **inverted-barometer surface pressure bump** and an **asymmetric cyclonic wind-stress vortex** (Holland radial wind profile, counterclockwise in NH / clockwise in SH), driving storm surge, inertial wake oscillations, and coastal flooding!
4. **Lagrangian Drifter Buoys & Okubo–Weiss Trapping:** Release grids, rings, or clicked clusters of up to `500` massless virtual Argo/surface drifters advected via **4th-order Runge–Kutta (RK4)** using bilinearly interpolated C-grid `(u, v)` fields! Render glowing motion trails on the 2D map colored by local **Okubo–Weiss ($Q$)** (blue = trapped inside elliptic eddy cores, amber = stretched along hyperbolic filaments) and display live pair-separation / dispersion statistics!

---

## 2. Rust Implementation

### 2.1 `src/wasm-engine/src/live_perturb.rs`
- **`pub fn inject_eta_pulse(...)`:** Adds $\Delta\eta(x, y) = A \exp\left(-\frac{(x-x_0)^2 + (y-y_0)^2}{2\sigma^2}\right)$ to wet cells on BOTH `eta` and `eta_old` (prevents Leapfrog computational mode splitting!), and immediately refreshes `H = eta + d` and `H_old = eta_old + d`!
- **`pub fn inject_tracer_plume(...)`:** Adds Gaussian tracer patch onto wet cells (`tracer[k] = (tracer[k] + C * exp(...)).min(10.0)`).
- **`pub struct MovingCyclone`:**
  - Advances center $(x_c, y_c) \leftarrow (x_c + v_x \Delta t,\, y_c + v_y \Delta t)$ each step while `active == true`.
  - Evaluates Holland/Rankine cyclonic wind velocity $(u_{10}, v_{10})$ with peak wind `max_wind_ms` at radius `rmw_m` (tangential spin sign follows `sign(f0)`, or counterclockwise when `f0 == 0`), plus optional inverse-barometer atmospheric pressure gradient $-\frac{1}{\rho_0}\nabla p_a$!

### 2.2 `src/wasm-engine/src/drifters.rs`
- **`pub struct DrifterEnsemble`:** Stores up to `max_count` (default `500`) drifters with `(x, y)` in meters, `alive: bool`, and sampled local `okubo_weiss`.
- **Bilinear C-Grid Velocity Interpolation:** Interpolates staggered `u[j, i]` (located at `(i * dx, (j + 0.5) * dy)`) and `v[j, i]` (located at `((i + 0.5) * dx, j * dy)`) cleanly to arbitrary continuous coordinates `(x, y)`.
- **RK4 Advection (`advance_rk4`):** Advances every alive drifter by `dt`; reflects/halts drifters cleanly if they hit a land cell or dry cell (`mask_t == 0 || wet_t == 0`), and marks `alive = false` if they exit an open boundary.
- **Initial Patterns:** `grid_5x5`, `cross_transect`, `eddy_ring`, plus dynamic `spawn_drifters(&[(x, y)])` and `clear_drifters()`.

---

## 3. Frontend Interactive Tools (`src/web-lab/src/features/drifters-perturb/`)

1. **`PerturbDrifterToolbar.tsx`:** Mode selector directly accessible in Live Lab:
   - `Inspect` (default cursor)
   - `Drop Wave` (configurable amplitude & radius)
   - `Drop Dye` (enables tracer display automatically)
   - `Launch Cyclone` (click-and-drag vector sets cyclone track & translation speed!)
   - `Release Drifters` (single click, 5×5 patch, or clear all)
2. **`DrifterCanvasOverlay.tsx`:** Transparent Canvas2D layer aligned over the 2D WebGL2 map rendering crisp fading comet trails (`trailLength` ring buffer in UI state) + color-coded drifter dots + cyclone eye/RMW ring indicator + live dispersion readout (`mean pair separation`, `% trapped in OW < 0`).
3. **`registerDriftersPerturb.ts`:** Clean export for `labExtensionRegistry.ts`.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/wasm-engine/tests/drifter_perturb_tests.rs` (`cargo test --release`):
  1. **Solid-Body Rotation RK4 Accuracy:** In a steady solid-body rotation velocity field $u = -\Omega y, v = +\Omega x$, a drifter completes 1 full orbit returning to its start radius with relative radial error `< 1e-4`!
  2. **Wave Pulse Mass & Leapfrog Smoothness:** `inject_eta_pulse` updates both `eta` and `eta_old` identically so step 1 has zero odd–even time-split jump and exact volume increase $\Delta V = \sum \Delta\eta\,\Delta x\,\Delta y$.
  3. **Cyclone Vortex Symmetry & Track:** `MovingCyclone` translates smoothly and produces peak wind stress at $r = R_{\text{mw}}$ with zero stress at the eye ($r = 0$).
  4. **Land Boundary Guard:** Drifters approaching land cells never enter `mask_t == 0` or produce `NaN`.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
