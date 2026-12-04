# Handoff Brief — Stream `A4`: Live Step-by-Step RHS Force-Balance Inspector

- **Wave:** 3 (Numerical Algorithms Lab)
- **Git Branch:** `feat/a4-rhs-inspector` (branched from `develop` after Gate `C2`)
- **Language / Stack:** Rust (`f64` momentum term decomposition) + TypeScript / React 19
- **Exclusive Owned Paths:**
  - `src/wasm-engine/src/rhs_diagnostics.rs`
  - `src/wasm-engine/tests/rhs_balance_tests.rs`
  - `src/web-lab/src/features/rhs-inspector/**`
- **Read-Only Dependencies:** `src/wasm-engine/src/momentum.rs`, `grid.rs`, `config.rs`, `src/web-lab/src/contracts/worker.ts`

---

## 1. Mission

Turn SHEL's momentum equations into an **X-ray microscope for geophysical force balances**.  
When enabled, the Rust engine records each individual acceleration term of the depth-averaged momentum equation onto T-cell `f64` buffers (exposed via `CONTRACTS_V2` field IDs `20–33`):

$$\frac{\partial \mathbf{u}}{\partial t} \approx \underbrace{-g\nabla \eta}_{\text{PG}} + \underbrace{f \hat{\mathbf{k}} \times \mathbf{u}}_{\text{Coriolis}} \underbrace{- \frac{1}{H}\nabla\cdot(H\mathbf{u}\mathbf{u})}_{\text{Advection}} + \underbrace{\frac{\nu}{H}\nabla\cdot(H\nabla\mathbf{u})}_{\text{Viscosity}} + \underbrace{\frac{\boldsymbol{\tau}_w}{\rho_0 H}}_{\text{Wind}} - \underbrace{\frac{\boldsymbol{\tau}_b}{\rho_0 H}}_{\text{Bottom}}$$

Plus two dimensionless balance maps:
- **Geostrophic Residual** (`id = 32`): $R_{\text{geo}} = \frac{\|\text{PG} + \text{Cor}\|}{\|\text{PG}\| + \|\text{Cor}\| + 10^{-12}} \in [0, 1]$ (`0` = pure geostrophic equilibrium, `1` = ageostrophic gravity wave!)
- **Local Rossby Number** (`id = 33`): $\text{Ro}_{\text{loc}} = \frac{|\zeta|}{\max(|f|, 10^{-12})}$

Students can click any cell (or mooring probe) and watch a live **stacked horizontal force-balance bar chart** where **Pressure Gradient** and **Coriolis** literally snap into exact opposite-sign equilibrium as the gravity wave radiates away!

---

## 2. Rust Implementation (`src/wasm-engine/src/rhs_diagnostics.rs`)

1. **`pub struct RhsDiagnosticsBuffers`**:
   - Stores `enabled: bool` and 14 T-cell `Vec<f64>` fields (`pg_x/y`, `cor_x/y`, `adv_x/y`, `visc_x/y`, `wind_x/y`, `bot_x/y`, `geostrophic_residual`, `rossby_local`).
   - Zero allocation / zero runtime overhead when `enabled == false`!
2. **`pub fn compute_rhs_balance(...)`**:
   - Uses the **exact same C-grid discrete operators** as `momentum.rs` (sharing or mirroring the exact stencil weights for `pg`, `cor`, `adv`, `visc`, `wind`, `bot`), dividing each transport tendency on U/V faces by local face depth $H_u, H_v$ (with safe dry-cell guard) and averaging U/V faces to T-cell centers.
   - Exposes `pub fn copy_field_f32(&self, field_id: u32, out: &mut [f32]) -> bool` covering IDs `20..=33`.
3. **Exact Identity Guarantee:** On interior wet U/V faces (before T-cell interpolation), the sum of the 6 decomposed transport terms MUST equal `momentum::compute_rhs_u` / `compute_rhs_v` to `< 1e-13`!

---

## 3. Frontend Inspector UI (`src/web-lab/src/features/rhs-inspector/`)

1. **`ForceBalanceDrawer.tsx`**:
   - Toggle switch **"Live Force-Balance Capture"** (sends `SET_RHS_ENABLED` command).
   - Quick buttons to load any individual force term (`PG`, `Coriolis`, `Advection`, `Viscosity`, `Wind`, `Bottom`, `Geostrophic Residual`, `Local Rossby`) directly into the 2D or 3D colormap!
   - **Tug-of-War Stacked Bar Chart** for the currently selected cell `(ix, iy)` or Mooring Probe showing zonal (`x`) and meridional (`y`) accelerations in $\text{mm/s}^2$ (`10^-3 m/s^2`), color-coded by physical force, with a live regime badge:
     - `Geostrophic Balance` ($R_{\text{geo}} < 0.15$)
     - `Ekman / Wind–Friction Balance`
     - `Inertia–Gravity Wave Transient`
     - `Nonlinear Advective Regime` ($\text{Ro}_{\text{loc}} > 0.3$)
2. **`WakeAndChannelDiagnosticsPanel.tsx`** *(AI Tutor Von Kármán Validation Upgrade)*:
   - **Boundary-Masked Interior Wake-Box Stats:** Integrates enstrophy $Z_{\text{wake}}$, elliptic vortex fraction ($W < -0.2\sigma_W$), cyclone/anticyclone asymmetry ($|\zeta^+|/|\zeta^-|$), and inertial instability flag ($\zeta + f < 0$) strictly inside `wakeBox` so sponge corners never corrupt global metrics!
   - **Mooring Strouhal FFT / PSD:** Computes live FFT of any mooring probe's signed $v(t)$ or $\zeta(t)$ and reports dominant shedding frequency $f_s$ and Strouhal number $\text{St} = f_s D / U_0$.
   - **Section Flux Balance & Island $C_D(t), C_L(t)$:** Tracks $Q(x,t) = \int H u\,dy$ at inflow/outflow sections and integrates pressure + viscous force around any land island perimeter.
   - **Centerline Hovmöller $(x,t)$ Diagram:** Compact space–time heatmap along a chosen transect row separating advecting vortices ($U_v$) from boundary-reflected gravity waves ($c = \sqrt{gH}$).
3. **`registerRhsInspector.ts`**: Clean registration helper for `labExtensionRegistry.ts`.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/wasm-engine/tests/rhs_balance_tests.rs` (`cargo test --release`):
  1. **Exact Decomposition Sum Identity:** Sum of the 6 decomposed transport terms matches canonical `momentum.rs` `Ru` / `Rv` to `L_inf <= 1e-13` on a non-trivial rotating windy seamount state.
  2. **Geostrophic Balance Test:** For an exact geostrophic bump ($u_g = -(g/f)\partial\eta/\partial y$, $v_g = +(g/f)\partial\eta/\partial x$), `geostrophic_residual < 0.05` across the interior ring!
  3. **Zero-Cost Disabled Guard:** When `enabled == false`, `compute_rhs_balance` does zero work and allocates zero buffers.
- [ ] `src/web-lab/src/features/rhs-inspector/__tests__/ForceBalanceDrawer.test.tsx`:
  - Renders regime badges accurately for geostrophic, wind-friction, and wave-transient balance snapshots.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
