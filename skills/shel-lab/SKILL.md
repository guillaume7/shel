---
name: shel-lab
description: Assist students, researchers, and engineers with the SHEL WASM Numerical Laboratory — translating physical oceanography and coastal engineering problems into validated ScenarioConfig v1 JSONs, choosing open/closed boundary conditions, running fast headless Rust/WASM simulations and parameter sweeps via the `shel-lab` CLI, driving live SHEL browser tabs over CDP (`window.__SHEL_LAB__`), exporting reproducible artifacts (`scenario.json`, `telemetry.csv`, `<field>_final.csv`, `#scenario=` share URLs), and launching the zero-logging localhost CORS relay for BYOK providers.
---

# SHEL WASM Numerical Laboratory Skill (`shel-lab`)

Use this skill whenever the user wants to design, tune, validate, run, sweep, debug, or inspect 2D barotropic shallow-water equations (SWE) experiments in the **SHEL WASM Numerical Laboratory** — either headlessly from the terminal (`shel-lab` CLI) or interactively inside a live browser tab (`window.__SHEL_LAB__`).

## Quick Paths & CLI Invocation

- **CLI Entrypoint:** `node tools/shel-lab-cli/bin/shel-lab.mjs <command>` (or `shel-lab <command>` when linked via `npm link` in `tools/shel-lab-cli/`).
- **WASM Engine:** Consumes `src/web-lab/src/wasm-pkg/shel_wasm_engine_bg.wasm` directly via synchronous `initSync` in Node.js 20+ (450–4,500+ steps/s, zero browser required).
- **Deep References (read on demand):**
  - Full `window.__SHEL_LAB__` handle catalog & `data-shel-handle` DOM map: `references/handles-reference.md`
  - Quantitative physics tuning recipes & blow-up diagnostics: `references/physics-tuning-recipes.md`

---

## Core Workflow (4 Journeys)

### Journey 1 — Translate a Physical Problem into `ScenarioConfig v1`

1. **Pick the closest calibrated preset** instead of authoring JSON from scratch:
   ```bash
   shel-lab presets
   shel-lab init --preset ic-b-gaussian-wave --out scenario.json
   ```
   Built-in presets (matchable by ID or short code):
   - `IC-G` (`ic-g-geostrophic-seamount`): Rotating channel Taylor column over a submerged seamount.
   - `IC-B` (`ic-b-gaussian-wave`): Geostrophic adjustment radiating Poincaré gravity waves.
   - `C-SU` (`c-su-wind-shelf`): Wind-driven rotating shelf (Ekman transport, piecewise $C_d$).
   - `T-FT` (`t-ft-tracer-plume`): Advected & diffused passive tracer plume ($K = 5000\text{ m}^2/\text{s}$).
   - `WAKE` (`island-wake-vortex`): Barotropic jet shedding von Kármán eddies past a no-slip island.
   - `RUNUP` (`coastal-sloping-beach`): Shoaling wave climbing/draining a sloping beach (Wetting & Drying ON).
   - `TIDE` (`tidal-estuary-flooding`): Semi-diurnal $M_2$ Flather tidal forcing flooding intertidal flats.
   - `DAM` (`dam-break-channel`): Nonlinear 1.5 m dam-break bore inside a closed free-slip box.

2. **Scale the physics and grid before running:**
   - **Domain & resolution:** $L_x = n_x \Delta x$, $L_y = n_y \Delta y$. Keep $\ge 6$ cells across key bathymetric features (seamount $\sigma$, island radius, inlet width).
   - **Gravity wave speed:** $c_{\max} = \sqrt{g H_{\max}}$, where $H_{\max} = \max(d + \eta)$ on wet cells.
   - **Coriolis parameter:** $f_0 = 2\Omega\sin\phi$ ($\Omega = 7.292115\times 10^{-5}\text{ rad/s}$), $\beta = (2\Omega\cos\phi)/R_E$.
   - **Barotropic Rossby deformation radius:** $R_d = c_{\max} / |f_0|$. Ensure $R_d / \min(\Delta x, \Delta y) \ge 2$ cells when studying geostrophic adjustment or rotational dynamics.
   - **Froude number:** $\text{Fr} = U / c_{\max}$ (subcritical $\text{Fr} < 1$ for standard shelf/coastal flows).
   - **Cell Péclet number:** $\text{Pe}_{\text{num}} = U \min(\Delta x, \Delta y) / \nu$. For centered advection (`centered_flux_matlab`), keep $\text{Pe}_{\text{num}} \lesssim 2$ (or switch to `upwind_first`) to prevent grid-scale checkerboarding.
   - **Conservative timestep (`time.dt`):**
     - Target 1D gravity-wave $\text{CFL} = c_{\max} \Delta t / \min(\Delta x, \Delta y) \le 0.40$ (`leapfrog_asselin`) or $\le 0.45$ (`rk2_heun`), ensuring 2D $\text{CFL}_{2\text{D}} = c_{\max} \Delta t \sqrt{\Delta x^{-2} + \Delta y^{-2}} < 0.70$.
     - Explicit Laplacian viscosity limit (Leapfrog): $\text{Di}_\nu = \nu \Delta t / \min(\Delta x, \Delta y)^2 \le 0.08$ (hard instability above $0.25$).

3. **Patch parameters and validate immediately:**
   ```bash
   shel-lab patch --in scenario.json \
     --set time.dt=2 \
     --set physics.coriolis.f0=1e-4 \
     --set physics.viscosity.nu=50 \
     --out scenario.json

   shel-lab validate --in scenario.json --json
   ```
   `shel-lab validate` reports `c_max`, `cfl`, `cfl2d`, `suggestedSafeDt`, `R_d`, `Pe_num`, `viscNumber`, and exits non-zero if the configuration is unstable (`CFL >= 1.0` or `status === 'danger'`).

---

### Journey 2 — Choose Boundary Conditions & Avoid Reflections

Configure each side under `boundaryConditions.sides.{north,south,east,west}`:

| `kind` | When to use | Key tip |
| --- | --- | --- |
| `radiative` | Free outflow of gravity/Poincaré waves (Sommerfeld GWE) | Default for open-ocean adjustment (`IC-B`, `C-SU`). Set `tangentialRadiation: true` for oblique waves. |
| `flather` | Active tidal forcing (`externalEta.enabled=true`) or steady inflow/outflow (`WAKE`, `TIDE`) | Preserves mean sea level and transmits outgoing perturbations with minimal reflection. |
| `closed_freeslip` | Impermeable channel walls or closed-basin conservation studies (`DAM`, `IC-G` N/S) | Conserves closed-basin total volume to $< 10^{-14}$ relative drift. |
| `closed_noslip` | Coastal walls / estuaries where lateral boundary shear matters (`TIDE`) | Combine with `boundaryConditions.noslipWalls=true`. |
| `neumann` | Zero-gradient open extrapolation | Use sparingly; can drift in mean elevation without a sponge. |

**Preventing boundary reflections:**
- Enable a cosine sponge layer on absorbing sides:
  ```bash
  shel-lab patch --in scenario.json \
    --set boundaryConditions.sides.east.sponge.enabled=true \
    --set boundaryConditions.sides.east.sponge.widthCells=6 \
    --set boundaryConditions.sides.east.sponge.gamma=0.05
  ```
- For active tides on the western boundary:
  ```bash
  shel-lab patch --in scenario.json \
    --set boundaryConditions.sides.west.kind=flather \
    --set boundaryConditions.sides.west.externalEta.enabled=true \
    --set boundaryConditions.sides.west.externalEta.amplitude=1.4 \
    --set boundaryConditions.sides.west.externalEta.periodSec=44714
  ```

---

### Journey 3 — Run, Sweep, or Drive a Live Browser Lab

#### Option A: Headless Native-WASM Execution (Fastest for Verification & Sweeps)
```bash
# Single simulation run
shel-lab run --in scenario.json --steps 500 --sample-every 10 \
  --fields eta,speed,curl_t --out ./run-out/

# Automated parameter sweep (e.g., viscosity energy half-life curve)
shel-lab sweep --in scenario.json \
  --param physics.viscosity.nu --values 50,500,5000 \
  --steps 500 --sample-every 10 --out ./sweep-nu/
```
Valid `--fields` keys: `eta`, `H`, `d`, `u_t`, `v_t`, `speed`, `curl_t`, `divergence_t`, `strechrate_t`, `shearrate_t`, `okubo_weiss`, `pv_t`, `tracer`, `wet_mask`.

#### Option B: Drive a Live SHEL Browser Tab Over CDP (`window.__SHEL_LAB__`)
When Chromium/Chrome is launched with `--remote-debugging-port=9222` and has SHEL open:
```bash
# Inspect live app state, stability, telemetry, and registered handles
shel-lab live describe --cdp http://127.0.0.1:9222

# Invoke any handle directly inside the live UI (students watch live!)
shel-lab live invoke scenario.loadPreset --args '{"presetId":"ic-b-gaussian-wave"}' --cdp http://127.0.0.1:9222
shel-lab live invoke lab.highlightElement --args '{"domHandle":"builder.cfl-banner","title":"CFL Check","message":"Safe gravity-wave CFL."}' --cdp http://127.0.0.1:9222
shel-lab live invoke sim.runUntil --args '{"steps":200}' --cdp http://127.0.0.1:9222
```
See `references/handles-reference.md` for all core + Second Brain handles and DOM handles.

---

### Journey 4 — Extract, Analyze & Share Reproducible Artifacts

Every `shel-lab run` outputs a self-contained reproducibility directory:
- `scenario.json` — Exact `ScenarioConfig v1` archive.
- `telemetry.csv` — Full time series (`step`, `time`, `volume`, `totalVolume`, `kineticEnergy`, `potentialEnergy`, `totalEnergy`, `enstrophy`, `sqStrain`, `okuboWeiss`, `momentumU`, `momentumV`, `maxEta`, `minEta`, `maxSpeed`, `cfl`, `wetCellFraction`, `tracerMass`).
- `<field>_final.csv` — `ny × nx` row-major CSV matrix (`j=0` South, `i=0` West) for each requested field.
- `summary.json` — Conservation drifts (`volumeRelDrift`, `totalVolumeRelDrift`, `energyRatio`, `energyHalfLifeSec`, `tracerMassRelDrift`), peaks, wall time, `stepsPerSec`, stability diagnostics, and `#scenario=` link.

**Generate a clickable browser link at any time:**
```bash
shel-lab share-url --in scenario.json --base https://guillaume7.github.io/shel/
```
The generated `#scenario=<base64url>` token round-trips directly through the SHEL web app's `decodeScenarioFromUrlToken`.

**Optional Zero-Logging Localhost BYOK CORS Relay:**
If a browser user's BYOK AI provider (e.g., GitHub Models / Copilot Enterprise) blocks direct browser CORS, launch the local relay:
```bash
shel-lab relay --port 8787
```
- Binds strictly to `127.0.0.1` (never `0.0.0.0`).
- Strictly allowlists `models.github.ai`, `api.githubcopilot.com`, `api.openai.com`, `api.anthropic.com`, `generativelanguage.googleapis.com` (HTTP `403` for all others).
- Never logs headers, API keys, or payloads.

---

## Verification Checklist Before Answering a User

1. Always run `shel-lab validate --in <file>` after editing any `ScenarioConfig`.
2. If you run a simulation, inspect `summary.json`: verify `unstable === false`, finite `energyFinal`, and check `totalVolumeRelDrift` (`< 1e-12` expected for closed basins).
3. Include a clickable `shel-lab share-url` link when handing a tuned scenario back to the user so they can open it immediately in the live web lab.
