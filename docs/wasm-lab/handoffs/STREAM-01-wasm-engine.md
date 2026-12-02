# Handoff Brief — Stream 1: Rust WASM Shallow-Water Engine (`wasm-engine`)

- **Wave**: Wave 1 (Concurrent with Streams 2, 3, 4)
- **Exclusive Owned Paths**: `src/wasm-engine/src/*`, `src/wasm-engine/tests/*` (DO NOT edit `src/web-lab/*` or `docs/wasm-lab/CONTRACTS.md`)
- **Primary References**:
  - Architecture & ADRs: `docs/wasm-lab/ARCHITECTURE.md`
  - Frozen ABI & Schema: `docs/wasm-lab/CONTRACTS.md`
  - Calibrated Python reference (machine-precision parity with 2010 MATLAB):
    - `src/python/shel/model/solvers/waterlevel/continuity.py`
    - `src/python/shel/model/solvers/common/ministep.py`
    - `src/python/shel/model/solvers/momentum/{pressure,diffusion,friction}.py`
    - `src/python/shel/model/forcings/surface/wind.py`
    - `src/python/shel/model/boundary_conditions/{waterlevel,momentum}/strategies.py`
    - `src/python/shel/model/solvers/common/stepper.py`
    - `src/python/shel/model/solvers/time/{leapfrog,asselin}.py`
    - `src/python/shel/model/solvers/tracer/core.py`
    - `src/python/shel/model/diagnostics/{fields,pv,integrated}.py`
    - `src/python/shel/model/grid/masks.py`
  - Second Brain OBC Secret Recipes: `/home/guillaume-riflet/ov/vault01/vault01/wiki/concepts/open-boundary-conditions-secret-recipes.md`
  - Frozen Octave/Python Golden Fixtures: `tests/golden_wasm/{manifest,ic_b,ic_g,c_su,t_ft}.json`

---

## Mission

Implement the complete, zero-allocation-per-step, IEEE-754 double-precision (`f64`) **Rust Shallow-Water Equations Engine** in `src/wasm-engine/`, honoring the frozen `ShelEngine` `wasm-bindgen` ABI and `ScenarioConfig v1` schema, calibrated to **`L2_rel <= 1e-12`** against all four frozen Octave/Python golden fixtures, PLUS an opt-in **mass-conserving wetting-and-drying** module and **optional RK2/Heun & upwind/biharmonic method-builder extensions**.

---

## Required Modules (`src/wasm-engine/src/`)

1. **`config.rs`**: Complete `serde` deserialization for `ScenarioConfig v1` (already stubbed by Stream 0 — keep all existing JSON field names intact).
2. **`grid.rs`**: Flat row-major `(ny, nx)` C-grid indexing helpers (`idx_t`, `idx_u`, `idx_v`, `idx_w`), coordinates `(x_t, y_t)`, Coriolis field (`f`-plane + `beta`-plane), static land/water masks (`mask_t`, `mask_u`, `mask_v`) including exact MATLAB top-row V-face masking & face-symmetric no-slip flux masks (`masks.py`).
3. **`ic.rs`**:
   - Bathymetry presets: `flat`, `bump`, `seamount`, `step` (MATLAB slanted), `island` (`-99` land sentinel when dry-wet off, continuous terrain when dry-wet on), `sloping_beach`, `canyon`, `custom`.
   - Elevation presets: `flat`, `gaussian`, `dipole`, `dam_break`, `plane_wave`, `geostrophic_from_u` (`makeGeostLevelFromU` with land mask), `custom`.
   - Velocity presets: `zero`, `geostrophic_gyre` (`ugeo`/`vgeo`), `uniform_jet`, `solid_body`.
   - Tracer presets: `cylinder` (`cylindermap`), `gaussian`, `stripe`, `custom`.
4. **`continuity.rs`**: Flux-form continuity RHS matching `continuity.py` — **CRITICAL**: zero `RHSeta` on open-boundary T-strips (`open_sides`) and include neighbor `mask_t` factors so pre-OB `H_new` matches MATLAB `ComputeContinuity.m:18`.
5. **`momentum.rs`**:
   - Pressure gradient (`-g * H_u * d(eta)/dx`, zeroed on boundary/masked faces).
   - Flux-form advection (centered MATLAB stencil with neighbor `mask_u`/`mask_v`, plus optional `upwind_first` for Method Builder).
   - Conservative Laplacian viscosity (exact MATLAB `ComputeSpaceU_CS.m:76-84` un-averaged cross-stream `H_old` + neighbor masks, plus optional `biharmonic` for Method Builder).
   - Coriolis 4-point conservative average (`f_u * v_at_u * H_u`, `-f_v * u_at_v * H_v`).
   - Wind stress (`windstress_matlab` piecewise $C_d(|U|)$).
   - Bottom friction (`none`, `linear`, `loglaw_matlab` with `lb`, `karman`, `Cd >= 0.0025`, and exact non-reversing limiter).
6. **`obc.rs`**:
   - **CRITICAL Execution Order**: (1) `apply_eta_bc_per_side` → (2) refresh `H_np1 = eta_np1 + d` (unmasked!) → (3) `apply_momentum_bc_per_side` using fresh `eta_np1, H_np1, mask_u, mask_v`.
   - Exact MATLAB-mode `radiative` (GWE Sommerfeld), `flather` (GWE + Flather with exact East/West/North/South signs — NOT the 2010 thesis erratum!), `neumann` (GWE + Neumann), `radiatetan` tangential radiation, 4-side `sponge` layers (both `eta` and `u/v`), plus optional time-dependent external tidal forcing $\eta_{\text{ext}}(t) = A\sin(2\pi t / T + \varphi)$.
7. **`wetdry.rs`** (active when `wettingDrying.enabled == true`):
   - Mass-conserving ROMS/Uchiyama thin-film face gating (`hDry`, `hMin`, `dragRampDepth`): block outflow from dry cells ($H \le H_{\text{dry}}$) while permitting flooding when wet neighbor water surface exceeds dry bed elevation ($\eta_{\text{wet}} > -d_{\text{dry}} + H_{\text{dry}}$); conservative drainage flux guard so $H \ge H_{\min}$ everywhere without inventing mass.
8. **`tracer.rs`**:
   - Running time-averaged velocity `(u_a, v_a)` (`ComputeDiagnostics.m:86-87`).
   - Conservative upwind face-flux + diffusion (`ComputeSpaceT_UP_U`, `ComputeFaceFluxT_UP`) + adaptive `dttr` sub-stepping (`ComputeTracer_FT`).
9. **`diagnostics.rs`**:
   - Field diagnostics (`curl_w`, `shearrate_w`, `strechrate_t`, `divergence_t`, `okubo_weiss`, `pv_t` with `H[0, nx-1]` NE corner parity, `u_t`, `v_t`, `speed_t`, `wet_mask`).
   - MATLAB scalar telemetry (`volume`, `totalVolume`, `kineticEnergy`, `potentialEnergy`, `totalEnergy`, `enstrophy`, `sqStrain`, `okuboWeiss`, `momentumU`, `momentumV`, `maxEta`, `minEta`, `maxSpeed`, `cfl`, `wetCellFraction`, `tracerMass`).
10. **`stepper.rs` & `lib.rs`**:
    - Leapfrog + Robert–Asselin filter (`eta_old ← eta_n_filtered`, `H_old ← H_n_unfiltered`, `eta ← eta_np1`, `H ← eta_np1 + d`) + optional `rk2_heun` integrator.
    - Export all frozen `ShelEngine` methods in `lib.rs` with zero per-step heap allocations in the inner time loop.

---

## Acceptance Criteria & Verification Commands

1. **Native Golden Parity Tests** (`src/wasm-engine/tests/golden_parity.rs`):
   - Load `tests/golden_wasm/{ic_b,ic_g,c_su,t_ft}.json`, initialize from the exact initial state/config, run 100 steps, and assert:
     - `IC-B`: step 100 `eta, u, v, H` all `L2_rel <= 1e-12`
     - `IC-G`: step 100 `eta, u, v, H`, `curl_w`, `pv_t`, `KE`, `PE`, `volume` all `L2_rel <= 1e-12`
     - `C-SU`: step 100 `eta, u, v, H`, `pv_t`, `KE`, `PE` all `L2_rel <= 1e-12`
     - `T-FT`: step 100 `eta, u, v, H, tracer` all `L2_rel <= 1e-12`
2. **Wetting & Drying Unit Tests**:
   - Sloping beach run-up & run-down (100+ steps): `min(H) >= hMin`, zero NaN/Inf, global wet volume conserved to `<= 1e-12`, dry cells stay zero velocity, wet front advances and retreats smoothly.
3. **WASM Build & Size Gate**:
   ```bash
   cd src/wasm-engine
   cargo test --release
   wasm-pack build --target web --release --out-dir ../web-lab/src/wasm-pkg
   ```
   Confirm `0` failures and release `.wasm` builds cleanly.
4. **Update Board & Log**: Mark Stream 1 `DONE` in `docs/wasm-lab/PROGRAM_BOARD.md` with exact metrics and append a summary entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
