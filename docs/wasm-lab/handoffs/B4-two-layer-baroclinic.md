# Handoff Brief — Stream `B4`: Two-Layer Reduced-Gravity Baroclinic Mode ($\eta_1, \eta_2$)

- **Wave:** 4 (Geophysical Fluid Physics Sandbox)
- **Git Branch:** `feat/b4-two-layer` (branched from `develop` after Gate `C2`)
- **Language / Stack:** Rust (`f64` 2-layer C-grid solver) + TypeScript / React 19 / Three.js 2-surface translucent renderer
- **Exclusive Owned Paths:**
  - `src/wasm-engine/src/two_layer.rs`
  - `src/wasm-engine/tests/two_layer_tests.rs`
  - `src/web-lab/src/features/baroclinic/**`
- **Read-Only Dependencies:** `src/wasm-engine/src/config.rs`, `grid.rs`, `src/web-lab/src/contracts/*`, `three` (already installed in `src/web-lab`)

---

## 1. Mission

Extend SHEL beyond single-layer barotropic oceanography into **stratified two-layer baroclinic geophysical fluid dynamics**!

Real oceans have a warm, light upper mixed layer ($\rho_1 \approx 1025\text{ kg/m}^3$, thickness $h_1$) sitting atop a cold, dense abyssal layer ($\rho_2 \approx 1028\text{ kg/m}^3$, thickness $h_2$), coupled by the **reduced gravity** $g' = g \frac{\rho_2 - \rho_1}{\rho_2} \approx 0.029\text{ m/s}^2$.

Because $g' \ll g$, **internal gravity waves on the pycnocline ($\eta_2$)** travel **10–50× slower** than surface waves ($\eta_1$), have **10–100× larger vertical amplitude** (tens of meters inside the ocean for millimeter surface signatures!), and possess a much smaller **first baroclinic Rossby deformation radius** $R_{d,1} = \frac{1}{|f|}\sqrt{g' \frac{h_1 h_2}{h_1 + h_2}}$ — the exact length scale that sets the size of real mesoscale ocean eddies!

---

## 2. Two-Layer Governing Equations (`src/wasm-engine/src/two_layer.rs`)

On SHEL's exact Arakawa C-grid (`ny × nx` T-cells, `ny × (nx+1)` U-cells, `(ny+1) × nx` V-cells):

- **Layer Thicknesses:**
  $$h_1 = h_{1,0} + \eta_1 - \eta_2, \qquad h_2 = (d - h_{1,0}) + \eta_2$$
  (requiring $d > h_{1,0} + h_{\min}$ on wet two-layer cells, clamped safely if pycnocline approaches surface/bed).
- **Coupled Continuity Equations:**
  $$\frac{\partial h_1}{\partial t} + \nabla\cdot(h_1 \mathbf{u}_1) = 0, \qquad \frac{\partial h_2}{\partial t} + \nabla\cdot(h_2 \mathbf{u}_2) = 0$$
  Notice immediately: $\eta_1 = (h_1 + h_2) - d$ and $\eta_2 = h_2 - (d - h_{1,0})$!
- **Coupled Momentum Equations (Boussinesq Hydrostatic Pressure Gradients):**
  $$\frac{\partial \mathbf{u}_1}{\partial t} + (\mathbf{u}_1\cdot\nabla)\mathbf{u}_1 + f\hat{\mathbf{k}}\times\mathbf{u}_1 = -g\nabla\eta_1 + \nu\nabla^2\mathbf{u}_1 + \frac{\boldsymbol{\tau}_w}{\rho_1 h_1} - r_i(\mathbf{u}_1 - \mathbf{u}_2)$$
  $$\frac{\partial \mathbf{u}_2}{\partial t} + (\mathbf{u}_2\cdot\nabla)\mathbf{u}_2 + f\hat{\mathbf{k}}\times\mathbf{u}_2 = -g\nabla\eta_1 - g'\nabla\eta_2 + \nu\nabla^2\mathbf{u}_2 + r_i(\mathbf{u}_1 - \mathbf{u}_2) - \frac{\boldsymbol{\tau}_b}{\rho_2 h_2}$$
- **Time Integration:** **RK2 / Heun** (or Leapfrog + Asselin) on the coupled 6-field state $(h_1, u_1, v_1, h_2, u_2, v_2)$ with closed walls and Flather barotropic/radiative open boundaries.
- **Diagnostics Exposed (IDs `40–47` in `CONTRACTS_V2.md`):**
  - `eta2` (`40`), `h1` (`41`), `h2` (`42`), `u2_t` (`43`), `v2_t` (`44`), `baroclinic_shear` (`45`), `pv_layer1` (`46`), `pv_layer2` (`47`), plus `baroclinic_telemetry_json()` reporting internal APE $\frac{1}{2}\rho_2 g'\int \eta_2^2\,dA$, `ke1`, `ke2`, and theoretical internal Rossby radius $R_{d,1}$.
- **Sync Back to Barotropic View:** Keep `engine.eta = eta1`, `engine.u = u1`, `engine.v = v1` so all existing 2D/3D views and probes work seamlessly even before opening the baroclinic drawer!

---

## 3. Frontend Baroclinic Controls & Translucent 3D Dual-Surface View (`src/web-lab/src/features/baroclinic/`)

1. **`baroclinicPresets.ts`:** 3 calibrated presets for `registerPresetPack(...)`:
   - `B4-Internal-Gauss`: Pycnocline Gaussian dome ($\eta_2 = +15\text{ m}$, $\eta_1 = 0$) undergoing slow **baroclinic geostrophic adjustment** at scale $R_{d,1}$!
   - `B4-Internal-Kelvin`: Slow internal Kelvin wave creeping along a coastal wall!
   - `B4-Baroclinic-Shear`: Vertically sheared zonal jet ($u_1 = +0.3\text{ m/s}, u_2 = -0.3\text{ m/s}$) destabilizing into mesoscale baroclinic eddies!
2. **`BaroclinicThreeView.tsx`:** Three.js 3D viewport rendering **three stacked layers simultaneously**:
   - Opaque textured seabed ($-d$)
   - Glowing translucent **pycnocline interface** ($-h_{1,0} + \eta_2$, exaggerated vertically for clarity)
   - Semi-transparent **free surface** ($\eta_1$) above it!
3. **`BaroclinicControlDrawer.tsx`:** Sliders for $\Delta\rho = \rho_2 - \rho_1$, rest pycnocline depth $h_{1,0}$, interfacial drag $r_i$, and live readout of $g'$, internal wave speed $c_1$, and internal Rossby radius $R_{d,1}$.
4. **`registerBaroclinic.ts`:** Clean export for `labExtensionRegistry.ts`.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/wasm-engine/tests/two_layer_tests.rs` (`cargo test --release`):
  1. **Exact Layer Volume Conservation:** In a closed basin, BOTH $\sum h_1$ and $\sum h_2$ are conserved independently to relative error `< 1e-13` over 200 steps!
  2. **Internal Wave Phase Speed Verification:** In a non-rotating 1D/2D channel initialized with a pure baroclinic mode ($\eta_1 = 0$, Gaussian $\eta_2$), measured wave front celerity matches analytical $c_1 = \sqrt{g' \frac{h_1 h_2}{h_1 + h_2}}$ within `±6%`!
  3. **Rigid-Lid / Barotropic Limit Consistency:** When $\eta_2 = 0, u_1 = u_2, v_1 = v_2$, barotropic wave propagates at $c_0 = \sqrt{g (h_1 + h_2)}$ with negligible spurious internal mode excitation.
  4. **Zero Regression:** When `twoLayer.enabled == false`, zero memory allocated and all 8 existing SHEL Rust tests pass untouched.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
