# Handoff Brief — Stream `A3`: Shock-Capturing Finite-Volume Godunov Solver (`HLL` / `Rusanov`)

- **Wave:** 3 (Numerical Algorithms Lab)
- **Git Branch:** `feat/a3-fv-riemann` (branched from `develop` after Gate `C2`)
- **Language / Stack:** Rust (`f64`, zero external crates beyond existing `Cargo.toml`) + thin React preset/controls module
- **Exclusive Owned Paths:**
  - `src/wasm-engine/src/fv_riemann.rs`
  - `src/wasm-engine/tests/fv_riemann_tests.rs`
  - `src/web-lab/src/features/fv-controls/**`
- **Read-Only Dependencies:** `src/wasm-engine/src/config.rs`, `grid.rs`, `obc.rs`, `src/web-lab/src/contracts/scenario.ts`

---

## 1. Mission

Add an opt-in **conservative, shock-capturing, well-balanced Finite-Volume Godunov solver** (`integrator: 'fv_rusanov' | 'fv_hll'`) to the Rust WASM engine alongside SHEL's classical Arakawa C-grid Leapfrog solver.

This allows users — especially inside `A1` Twin-Engine Diff — to directly compare:
- **Classical C-grid CTCS Leapfrog** (minimal dispersion for smooth subcritical gravity waves, but produces Gibbs ringing on shocks/hydraulic jumps), vs.
- **Well-Balanced Finite-Volume HLL / Rusanov** (Audusse et al. 2004 hydrostatic reconstruction — strictly nonnegative water depth $H \ge 0$, exact Lake-at-Rest preservation over bumpy bathymetry, crisp oscillation-free bores and supercritical dam-breaks!).

---

## 2. Numerical Formulation (`src/wasm-engine/src/fv_riemann.rs`)

### 2.1 Conservative Cell-Centered State (Mapped Cleanly to SHEL's T/U/V Arrays)
Work on cell-centered conserved variables $\mathbf{U}_{j,i} = (H, q_x, q_y) = (H, H u_T, H v_T)$ on the `ny × nx` T-cell mesh, where bed elevation is $z_b = -d$ (so water surface $\eta = H + z_b = H - d$):
$$\frac{\partial \mathbf{U}}{\partial t} + \frac{\partial \mathbf{F}(\mathbf{U})}{\partial x} + \frac{\partial \mathbf{G}(\mathbf{U})}{\partial y} = \mathbf{S}_{\text{bed}} + \mathbf{S}_{\text{cor}} + \mathbf{S}_{\text{wind}} + \mathbf{S}_{\text{bot}} + \mathbf{S}_{\text{visc}}$$

### 2.2 Audusse et al. (2004) Hydrostatic Reconstruction (Exact Well-Balancing)
At each face $i + \frac{1}{2}$ between left cell $L$ and right cell $R$:
1. Optional 2nd-order **MUSCL** slope reconstruction with **minmod** limiter on $(\eta, z_b, u, v)$ (or 1st-order piecewise constant when `finiteVolume.reconstruction == 'piecewise_constant'`).
2. Interface bed level: $z_{i+1/2} = \max(z_{b,L}, z_{b,R})$.
3. Reconstructed non-negative face depths:
   $$H^*_L = \max(0,\, \eta_L - z_{i+1/2}), \qquad H^*_R = \max(0,\, \eta_R - z_{i+1/2})$$
4. **Rusanov (Local Lax–Friedrichs) Flux:**
   $$s_{\max} = \max\left(|u_L| + \sqrt{g H^*_L},\; |u_R| + \sqrt{g H^*_R}\right), \qquad \mathbf{F}_{\text{Rus}} = \frac{1}{2}(\mathbf{F}_L^* + \mathbf{F}_R^*) - \frac{s_{\max}}{2}(\mathbf{U}_R^* - \mathbf{U}_L^*)$$
5. **HLL (Harten–Lax–van Leer) Flux:**
   $$s_L = \min(u_L - \sqrt{g H^*_L},\; u_R - \sqrt{g H^*_R}), \qquad s_R = \max(u_L + \sqrt{g H^*_L},\; u_R + \sqrt{g H^*_R})$$
   Use exact upwind flux if $s_L \ge 0$ or $s_R \le 0$, and HLL intermediate flux otherwise (far sharper contacts & rarefactions than Rusanov!).
6. **Well-Balanced Bed-Slope Source Term:**
   $$S_{\text{bed},x} = \frac{g}{2\Delta x}\left[(H^*_{i+1/2,L})^2 - H_L^2 + H_R^2 - (H^*_{i-1/2,R})^2\right]$$
   guarantees **exact machine-precision preservation** of a still lake ($\eta = \text{const}, u = v = 0$) over arbitrary seamounts, trenches, and dry islands!
7. **Time Integration:** 2-stage **SSP-RK2 (Heun)** time step with desingularized velocity recovery $u = \frac{\sqrt{2}\,H\,q_x}{\sqrt{H^4 + \max(H, \epsilon)^4}}$ (`Kurganov-Petrova` wet/dry positivity!), plus C-grid face projection of `(u, v)` back to `u[ny*(nx+1)]`, `v[(ny+1)*nx]` so all existing SHEL diagnostics (`TE/KE/PE`, `curl`, `OW`, `PV`, tracer) work seamlessly!
8. **Boundary Conditions:** Solid wall mirror (`u_ghost = -u_in`), transmissive Neumann (`U_ghost = U_in`), and Flather/characteristic open-boundary ghost state.

---

## 3. Public Rust Module API & Frontend Controls

- **`src/wasm-engine/src/fv_riemann.rs`:**
  - `pub struct FvWorkspace { ... }`
  - `pub fn step_fv_riemann(...)` callable directly from `stepper.rs` during Gate `INT` when `cfg.time.integrator` is `FvRusanov` or `FvHll`.
- **`src/web-lab/src/features/fv-controls/`:**
  - `fvPresets.ts`: 2 calibrated shock/bore scenarios (**1D/2D Ritter Dam-Break** and **Transcritical Flow Over a Submerged Bump**).
  - `FvSolverControlsCard.tsx`: UI toggle for `Rusanov` vs `HLL`, `1st-order` vs `MUSCL minmod`, and `Well-Balanced` switch.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/wasm-engine/tests/fv_riemann_tests.rs` (`cargo test --release`):
  1. **Lake-at-Rest Well-Balancing:** Flat $\eta = 0$ over a steep submerged seamount + emergent dry island maintains $\max|\eta| < 10^{-14}$ and $\max|u| < 10^{-14}$ over 200 steps!
  2. **Mass Conservation (Closed Basin):** $\left|\sum H(t) - \sum H(0)\right| / \sum H(0) < 10^{-13}$ across a violent dam-break with wetting & drying.
  3. **Positivity Preservation:** $H_{j,i} \ge 0$ everywhere for a dry-bed Ritter dam-break ($H_L = 5\text{ m}, H_R = 0\text{ m}$), with zero `NaN`s and bore front speed matching analytical Ritter rarefaction/shock bounds!
  4. **HLL vs. Rusanov Sharpness:** Assert HLL produces a steeper (less diffused) shock front than Rusanov on identical 1D dam-break.
  5. **Zero Regression:** All 8 existing SHEL Rust tests still pass.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
