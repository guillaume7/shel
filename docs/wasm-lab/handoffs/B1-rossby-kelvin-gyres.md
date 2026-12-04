# Handoff Brief — Stream `B1`: $\beta$-Plane Wind-Driven Gyres (Stommel/Munk) & Coastal/Equatorial Kelvin Waves

- **Wave:** 4 (Geophysical Fluid Physics Sandbox)
- **Git Branch:** `feat/b1-gyres-kelvin` (branched from `develop` after Gate `C2`)
- **Language / Stack:** Rust (`f64` wind-curl & wave initializers) + TypeScript / React 19
- **Exclusive Owned Paths:**
  - `src/wasm-engine/src/forcing_presets.rs`
  - `src/wasm-engine/tests/gfd_gyre_kelvin_tests.rs`
  - `src/web-lab/src/features/presets-gfd/**`
- **Read-Only Dependencies:** `src/wasm-engine/src/config.rs`, `grid.rs`, `momentum.rs`, `src/web-lab/src/contracts/scenario.ts`

---

## 1. Mission

Unlock classic **basin-scale and coastal geophysical fluid dynamics (GFD)** phenomena that every oceanography textbook (Pedlosky, Vallis, Gill, Cushman-Roisin) teaches:

1. **Stommel & Munk Wind-Driven Ocean Gyres ($\beta$-Plane Western Boundary Intensification):**
   - Spatially varying zonal wind stress $\tau_x(y) = -\tau_0 \cos(\pi y / L_y)$ (single subtropical gyre) and $\tau_x(y) = -\tau_0 \cos(2\pi y / L_y)$ (subtropical + subpolar double gyre).
   - Because `grid.rs` already supports `CoriolisMode::BetaPlane` ($f(y) = f_0 + \beta (y - y_c)$), students toggle $\beta = 0$ vs. $\beta = 2 \times 10^{-11}\text{ m}^{-1}\text{s}^{-1}$ and watch a **symmetric basin gyre violently crowd against the Western wall** to form a fast Gulf Stream / Kuroshio Western Boundary Current (width $\delta_S = r / (\beta H)$ in Stommel regime, $\delta_M = (\nu / \beta)^{1/3}$ in Munk regime)!
2. **Northern-Hemisphere Coastal Kelvin Wave:**
   - Coast-trapped gravity wave decaying exponentially offshore at the Rossby deformation radius $R_d = \sqrt{g H}/f$, propagating **cyclonically with the coast on its right** in the Northern Hemisphere at exact shallow-water speed $c = \sqrt{g H}$!
   - Flip $f \to -f$ (Southern Hemisphere) and watch the Kelvin wave propagate with the coast on its **left**!
3. **Equatorial Kelvin Wave (Equatorial $\beta$-Plane, $f_0 = 0, \beta > 0$):**
   - Trapped symmetrically around the equator ($y = y_c$) with Gaussian meridional decay $e^{-\beta y^2 / (2 c)}$, propagating strictly **Eastward** at speed $c = \sqrt{g H}$ with purely zonal velocity $u = \sqrt{g/H}\,\eta, v = 0$!
4. **Sustained Channel Inflow & Periodic E–W OBC (Von Kármán Vortex Street Upgrade — from AI Tutor Audit):**
   - Adds **`periodic`** East–West channel wrapping AND **`inflow_geostrophic`** active boundary/sponge relaxation toward $(u_{\text{ext}} = U_0,\; \eta_{\text{ext}} = \eta_{\text{geo}}(y))$ instead of zero — solving the background inflow collapse and corner vorticity artifacts on sustained barotropic/reduced-gravity island wakes!
   - Includes a calibrated **`B1-VonKarman-Sustained`** preset (`Re ≈ 100`, `D/Δx ≥ 24`, sustained `U₀ = 0.5 m/s`, `St ≈ 0.16–0.17` vortex shedding!).

---

## 2. Rust Implementation (`src/wasm-engine/src/forcing_presets.rs`)

1. **Spatial Wind-Stress Evaluator:**
   - `pub fn wind_stress_u_at(j: usize, i: usize, grid: &Grid, cfg: &ScenarioConfig) -> f64`
   - `pub fn wind_stress_v_at(j: usize, i: usize, grid: &Grid, cfg: &ScenarioConfig) -> f64`
   - Supports `Uniform` (exact `v1` parity!), `SingleGyreCosine` ($\tau_x = -\tau_0 \cos(\pi y / L_y)$), `DoubleGyreSinusoidal` ($\tau_x = -\tau_0 \cos(2\pi y / L_y)$), and `ZonalChannelJet`.
2. **Kelvin Wave Initial Condition Generators:**
   - `pub fn build_coastal_kelvin_ic(grid: &Grid, cfg: &ScenarioConfig, d: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>)`
     - Along Southern wall (`j = 0`): $\eta(x, y) = A \exp\left(-\frac{(x - x_0)^2}{2\sigma_x^2}\right) \exp\left(-\frac{y}{R_d}\right)$, $u(x, y) = \text{sign}(f)\sqrt{\frac{g}{H}}\,\eta$, $v = 0$ (propagates East along the Southern coast in NH, coast on right!).
   - `pub fn build_equatorial_kelvin_ic(grid: &Grid, cfg: &ScenarioConfig, d: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>)`
     - Centered at $y_c$: $\eta(x, y) = A \exp\left(-\frac{(x - x_0)^2}{2\sigma_x^2}\right) \exp\left(-\frac{\beta (y - y_c)^2}{2 c}\right)$, $u = \sqrt{g/H}\,\eta$, $v = 0$.

---

## 3. Frontend GFD Preset Pack & Analytical Overlay (`src/web-lab/src/features/presets-gfd/`)

1. **`gfdPresets.ts`:** 4 calibrated, CFL-safe presets ready for `registerPresetPack(...)`:
   - `B1-Stommel`: Single-gyre $\beta$-plane basin with linear bottom drag (Western Boundary Intensification!).
   - `B1-Munk-DoubleGyre`: Double-gyre wind curl with lateral viscosity $\nu$ producing a separating western boundary jet & eddy shedding!
   - `B1-Coastal-Kelvin`: Coast-trapped Kelvin wave on Southern coast ($R_d \approx 10\text{ km}$, open East/West Flather boundaries).
   - `B1-Equatorial-Kelvin`: Equatorial $\beta$-plane eastward wave guide ($f_0 = 0, \beta = 2.28 \times 10^{-11}\text{ m}^{-1}\text{s}^{-1}$).
2. **`GfdTheoryBadge.tsx`:** Displays live analytical scales for the active scenario: Stommel boundary layer width $\delta_S$, Munk layer width $\delta_M$, Rossby deformation radius $R_d$, equatorial deformation radius $L_{\text{eq}} = \sqrt{c/\beta}$, and theoretical wave speed $c = \sqrt{g H}$.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/wasm-engine/tests/gfd_gyre_kelvin_tests.rs` (`cargo test --release`):
  1. **Stommel Western Intensification Proof:** Under identical single-gyre wind curl on a closed basin with $\beta > 0$ and linear bottom drag, peak meridional speed $|v|$ in the western quarter (`i < nx/4`) exceeds peak $|v|$ in the eastern quarter (`i > 3*nx/4`) by **> 2.5×**!
  2. **Coastal Kelvin Direction & Speed:** On a Southern wall with $f > 0$, centroid $x_{\text{peak}}(t)$ advances **Eastward** at speed within `±8%` of $c = \sqrt{g H}$ while offshore amplitude remains trapped within $R_d$.
  3. **Equatorial Kelvin Eastward Propagation:** With $f_0 = 0, \beta > 0$, pulse propagates strictly Eastward at $\approx \sqrt{g H}$ with negligible westward energy leakage.
  4. **Zero Regression:** `Uniform` wind pattern matches existing `C-SU` golden test bit-for-bit.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
