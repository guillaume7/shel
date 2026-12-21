# SHEL v5.0 & v5.1 — Planetary Cubed-Sphere GFD & Inverse Data Assimilation

## v5.0 Planetary Cubed-Sphere GFD (`src/wasm-engine/src/planetary/`, `src/web-lab/src/features/planetary/`)
- Equiangular gnomonic cubed-sphere (`C24` / `C36 x 6`) with zero polar singularity and exact 12-edge rotated halo conservation (`grid.rs`, `solver.rs`, `earth.rs`).
- 12 planetary presets across Phases 1–3 (`presets.rs`, `planetaryPresets.ts`): Williamson 2 & 6 (Rossby–Haurwitz m=4), Galewsky Jet, Jupiter Banded Jets (Rhines scale), Earth Global Tsunami, 3D sigma-coordinate Held–Suarez (1994) GCM, Tidally Locked Exoplanet, 3D Boussinesq Earth Global Ocean (OGCM), Clausius–Clapeyron Moist ITCZ, and Budyko–Sellers Snowball Earth sea-ice albedo hysteresis with live `S/S_0` slider.
- UI: `Globe3DViewport.tsx` (Three.js + bilinear Canvas2D orthographic fallback + white sea-ice overlay), `ZonalMeanPanel.tsx`, `MeridionalSlicePanel.tsx`.
- Verification: 12/12 Rust planetary tests pass; React 19 StrictMode worker disposal fixed in `labStore.ts`.

## v5.1 Inverse GFD: EnKF & Exact Discrete Adjoint Studio (`src/wasm-engine/src/assimilation/`, `src/web-lab/src/features/assimilation/`)
- Standalone `#[wasm_bindgen] DataAssimilationLab` (`mod.rs`), registered in `registerExtensions.ts` under `Tools -> DA / Adjoint`.
- `enkf.rs`: Serial Stochastic EnKF with Gaspari–Cohn (1999) compact-support localization, multiplicative covariance inflation, Mooring Buoys vs. Satellite Altimetry Swath, and cross-variate `(eta, u, v)` updates (wave-consistent initial velocity scaling `0.25 * sqrt(g/H) * deta`).
- `adjoint.rs`: Exact discrete transpose of linearized C-grid SWE (coastal surge sensitivity) and 2D upwind advection–diffusion tracer (backward pollutant source inversion). Invariant: `u.fill(0.0); v.fill(0.0);` before interior loops guarantees machine-precision dot-product identity (`7.28e-14` SWE, `2.30e-15` tracer).
- Pedagogy & Docs: `docs/ENKF_ADJOINT_GUIDE.md`, 6 new KaTeX Lexicon entries, 3 new Second Brain seed notes (34 total), updated AI Tutor `systemPrompt.ts`, and Obsidian wiki notes (`planetary-cubed-sphere-gcm-and-snowball-earth.md`, `enkf-data-assimilation-and-discrete-adjoints.md`).

- **Related memories**: `mem:architecture_and_authority`, `mem:wasm_lab_program_and_contracts`