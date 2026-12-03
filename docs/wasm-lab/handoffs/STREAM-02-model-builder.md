# Handoff Brief — Stream 2: Model Builder Construction Kit (`model-builder`)

- **Wave**: Wave 1 (Concurrent with Streams 1, 3, 4)
- **Exclusive Owned Paths**: `src/web-lab/src/features/builder/*` (DO NOT edit `src/web-lab/src/contracts/*`, `src/web-lab/src/App.tsx`, or other `features/*` directories!)
- **Primary References**:
  - Architecture & ADRs: `docs/wasm-lab/ARCHITECTURE.md`
  - Frozen Contracts: `docs/wasm-lab/CONTRACTS.md` & `src/web-lab/src/contracts/scenario.ts`
  - Shared UI primitives: `src/web-lab/src/components/*`

---

## Mission

Build a rich, geophysics-first **Model Builder Construction Kit** in `src/web-lab/src/features/builder/` allowing modellers to visually design, validate, and export complete shallow-water scenarios (`ScenarioConfig v1`) before clicking **"Run in Laboratory"**.

---

## Required Sub-Modules (`src/web-lab/src/features/builder/`)

1. **`ModelBuilderWorkspace.tsx`** (default exported component mounted by `App.tsx` slot):
   - Receives `{ scenario, onChangeScenario, onRunScenario, onOpenLexicon(entryId), onOpenStencil(preset) }`.
   - Clean 2-pane studio layout: Left tabbed Construction Kit controls + Right live interactive 2D Canvas Preview (Bathymetry / $\eta_0$ / Land-Mask / OBC Compass Overlay) + Top Preset Bar & Stability Health Strip.
2. **`PresetGallery.tsx`**:
   - Curated scientifically authentic presets using `ScenarioConfig v1`:
     1. `IC-G` Geostrophic Seamount (calibrated SHEL benchmark)
     2. `IC-B` Gaussian Surface Wave (open radiative benchmark)
     3. `C-SU` Wind-Driven Rotating Shelf (Ekman + viscosity benchmark)
     4. `T-FT` Advected & Diffused Tracer Plume (calibrated tracer benchmark)
     5. Island Wake / Vortex Street (flow past cylindrical island)
     6. Coastal Sloping Beach Run-Up (wetting & drying enabled!)
     7. Tidal Estuary Flooding (wetting & drying + periodic tidal $\eta_{\text{ext}}$ Flather boundary!)
     8. Dam Break Channel (sharp $\eta_0$ discontinuity + closed free-slip walls)
   - JSON Export / Import + URL-shareable config serialization.
3. **`BathymetryKit.tsx` + `InteractiveCanvasSculptor.tsx`**:
   - Preset selector (`flat`, `bump`, `seamount`, `step`, `island`, `sloping_beach`, `canyon`, `custom`) with physical parameter sliders (`depth0`, `amp`, `sigma`, `radius`, `slope`, `x0`, `y0`).
   - **Interactive 2D Brush Sculptor** on HTML5 Canvas: Raise Seabed (shoal/island), Lower Seabed (trench/canyon), Paint Dry Land, Smooth, Reset — writes directly into `bathymetry.customDepth` (`Float32`/number array) with live bathymetry contour preview & depth cursor readout (`x, y, d(x,y)`).
4. **`InitialSurfaceKit.tsx`**:
   - Water surface $\eta_0$ preset selector (`flat`, `gaussian`, `dipole`, `dam_break`, `plane_wave`, `geostrophic_from_u`, `custom`) + interactive "Drop Wave / Paint $\eta_0$" canvas brush mode.
   - Initial velocity (`zero`, `geostrophic_gyre`, `uniform_jet`, `solid_body`) & Passive Tracer release kit (`enabled`, diffusivity $K$, `cylinder`, `gaussian`, `stripe`, center/radius/offset).
5. **`PhysicsForcingKit.tsx` + `CflGuardBanner.tsx`**:
   - Grid resolution (`nx`, `ny`, `dx`, `dy`) and Time controls (`dt`, `numSteps`, `asselinNu`, `integrator`).
   - Gravity $g$, density $\rho_0$, **Coriolis Builder** (toggle $f$-plane vs $\beta$-plane, latitude slider $\phi \in [-90^\circ, 90^\circ]$ computing $f_0 = 2\Omega\sin\phi$ and $\beta = 2\Omega\cos\phi/R_E$, or direct numeric $f_0$).
   - Horizontal viscosity $\nu$ + Advection scheme + Bottom friction (`none`, `linear`, `loglaw_matlab`) + **Interactive Wind-Rose Vector Dial** ($u_{\text{wind}}, v_{\text{wind}}$ speed & compass angle).
   - **Live Stability & CFL Guard**: computes gravity-wave phase speed $c_{\max} = \sqrt{g H_{\max}}$, Courant number $\text{CFL} = c_{\max} \Delta t / \min(\Delta x, \Delta y)$, viscous diffusion number $\nu \Delta t / \Delta x^2$, and Rossby deformation radius $L_R = c_{\max}/|f_0|$ — displays green/amber/red status and offers a **"Suggest Safe $\Delta t$"** 1-click button!
6. **`OpenBoundaryKit.tsx`**:
   - Visual **4-Edge Compass Configurator** (North / South / East / West independently + "Apply to All 4 Sides" shortcut).
   - Per-side boundary kind (`closed_noslip`, `closed_freeslip`, `radiative`, `flather`, `neumann`), toggle `tangentialRadiation (radiatetan)`, `sponge` (width & damping $\gamma$), and external tidal forcing $\eta_{\text{ext}}(t)$ (`amplitude`, `periodSec`, `phaseRad`).
   - Contextual `?` icons linking to Lexicon entries (`obc-radiative`, `obc-flather`, `obc-neumann`, `obc-sponge`, `secret-obc-order`) AND **"Inspect Stencil →"** buttons that jump directly to the Stencil Lab pre-loaded with that exact boundary bitmask!
7. **`WettingDryingKit.tsx`**:
   - Toggle `wettingDrying.enabled`, sliders for `hDry`, `hMin`, `dragRampDepth`, live dry/wet cell percentage preview against current bathymetry + $\eta_0$, and 1-click switch to coastal run-up / tidal flat presets.

---

## Acceptance Criteria & Verification

1. Export `ModelBuilderWorkspace` from `src/web-lab/src/features/builder/index.ts`.
2. Add Vitest unit tests in `src/web-lab/src/features/builder/__tests__/builder.test.ts` verifying:
   - CFL calculation & safe-$\Delta t$ recommendation
   - Coriolis latitude-to-$(f_0, \beta)$ conversion
   - Preset generation produces valid `ScenarioConfig v1` objects for all 8 presets
   - Bathymetry brush sculpting updates `customDepth` with correct `(ny, nx)` indexing
   - Scenario JSON round-trip serialization.
3. Run:
   ```bash
   cd src/web-lab
   npm run typecheck
   npm run test -- src/features/builder
   npm run build
   ```
   All exit `0`.
4. Update Stream 2 status to `DONE` in `docs/wasm-lab/PROGRAM_BOARD.md` and append a short entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
