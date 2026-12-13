# MOHID-Parity Epics Roadmap & 4-Tier Headless Verification Methodology

- **Status:** Active (`Epic E5.0`, `Epic E5.1`, `Epic E5.2`, `Epic E6.0`, `Epic E7.0` VERIFIED; `Epic E8.0` NEXT)
- **Contract Reference:** [CONTRACTS_V3.md](../../wasm-lab/CONTRACTS_V3.md) & `/home/guillaume-riflet/git/Mohid/docs/aibrain/mohid_zip_shel_contract.md`
- **MOHID Reference Clone:** `/home/guillaume-riflet/git/Mohid` (`origin/master` @ `4003cdfa`, push-locked via `no_push`)

---

## 1. 4-Tier Headless Verification Methodology

Every numerical solver, forcing operator, biogeochemical kinetic module, and input parser added across Waves 5–8 MUST pass all applicable tiers headlessly before sign-off:

| Tier | Harness & Command | What It Proves | Acceptance Gate |
|---|---|---|---|
| **Tier 1: Conservation, Positivity & Well-Balancing** | Rust `cargo test --release` (`tests/common/mod.rs`) | Discrete volume/mass/stoichiometric closure, non-negativity ($H \ge h_{\min}$, $C_m \ge 0$), lake-at-rest well-balancing, uniform field preservation | Closed-basin $|\Delta V / V_0| \le 10^{-12}$, lake-at-rest $\le 10^{-14}$, `0` NaN/Inf |
| **Tier 2: Analytical Benchmarks, MMS & Convergence** | Rust `cargo test --release` | Exact analytical recovery (1D seiche, harmonic synthesis, river dilution, inverted barometer, Bateman nitrification, Streeter–Phelps DO sag, Krone settling, 1D diffusion Gaussian) + observed convergence order $p = \log_2(e_h / e_{h/2})$ | Analytical match within discretization bound; $p \ge 1.0$ (1st order) or $p \ge 1.8$ (2nd order) |
| **Tier 3: Compiled `.wasm` & Headless CLI Gate** | `wasm-pack build --target web --release` + Node.js (`tools/shel-lab-cli`) | Real browser-target `.wasm` binary matches native Rust telemetry, meets throughput (`steps/s`) and memory (`memory_bytes_estimate()`) budgets, and runs native MOHID `.zip` smoke bundles | Exit `0`, zero WASM traps, memory regression $\le 0$, TS `npm run typecheck` clean |
| **Tier 4: MOHID Golden Oracle Regression** | `tests/golden_mohid/*.json` + `cargo test --release` | Frozen 0D/1D/2D outputs from compiled Fortran MOHID (`ModuleWaterQuality`, `ModuleHydrodynamic`, etc.) + Stage 2 `mixed_f64_f32` vs `strict_f64` equivalence | `strict_f64` matches MOHID fixture; `mixed_f64_f32` vs `strict_f64` $L_{2,\text{rel}} \le 10^{-5}$, volume drift $\le 10^{-13}$ |

---

## 2. Successive Epics (Waves 5–8)

### Epic E5.0 (Wave 5A): Headless Harness, `CONTRACTS_V3`, Memory Diet Phase 1 & Semi-Implicit ADI
- **Status:** `Verified` (`43/43` `cargo test --release` incl. `4/4` golden parity `<= 8.7e-15` & `7/7` ADI/memory verification tests; `wasm-pack` clean; headless `.wasm` gate `ok: true` at `CFL = 8.51`, `335.5 steps/s`, `321.6 B/cell` minimal; `npm run typecheck` clean)
- **Invariants:**
  - All 36 existing Rust tests (including 4/4 `tests/golden_wasm/` Octave parity `<= 8.7e-15`) remain bit-exact.
  - Lazy-allocated `SolverWorkspace` buffers (`rk_ws`, `biharm_ws`, `tracer_ws`, `adi_ws`) allocate `0` bytes when unused; `ShelEngine::memory_bytes_estimate()` reports exact live capacity.
  - `semi_implicit_adi` uses segmented 1D Thomas tridiagonal sweeps over contiguous wet segments with implicit bottom drag and Flather/OBC conductance.
- **Acceptance Scenarios:**
  - **SC-01 (High-CFL Stability):** Given a coastal/basin grid at $\mathrm{CFL}_{\text{wave}} = 8.0$ where `leapfrog_asselin` diverges, when `semi_implicit_adi` runs 150 steps, then all fields stay finite, energy stays bounded, and closed-basin volume drift $|\Delta V / V_0| \le 10^{-12}$.
  - **SC-02 (Well-Balancing & Seiche Accuracy):** Lake-at-rest over variable bathymetry + masked walls stays $\le 10^{-14}$; 1D standing seiche matches analytical frequency and converges under $\Delta t$ refinement.
  - **SC-03 (Wet/Dry & Tidal Flather):** Sloping-beach run-up/run-down conserves mass ($\le 10^{-11}$) with $H \ge h_{\min}$; West M2 Flather boundary at $\mathrm{CFL}_{\text{wave}} = 6.0$ remains stable.
  - **SC-04 (Memory Diet):** Minimal `ShelEngine` (`leapfrog_asselin`, no tracer/RK2/biharmonic) reports substantially lower `memory_bytes_estimate()` than the ~397 B/cell baseline.

### Epic E5.1 (Wave 5B): Stage 1 MOHID Forcings & Flux Boxes in Rust WASM
- **Status:** `Verified` (`50/50` `cargo test --release` incl. `4/4` golden parity `<= 8.7e-15` & `7/7` `stage1_forcings_tests`; `wasm-pack` clean; headless Node.js `.wasm` gate + `npm run typecheck` clean)
- **Scope:** Implemented `tidal_forcing.rs` (multi-constituent `M2, S2, N2, K2, K1, O1, P1, Q1, M4, MS4` harmonics & clamped piecewise-linear boundary series), `atmosphere.rs` (piecewise-linear wind series & hydrostatic inverted barometer $\Delta\eta_{\text{IB}}$), `discharges.rs` (cell continuity sources $Q(t)/(\Delta x\Delta y)$ with `slowStartSec` ramp + `isOutflow` sign flip + conservative tracer mixing across `semi_implicit_adi`, `rk2_heun`, and `leapfrog_asselin`), `flux_boxes.rs` (ray-cast polygon rasterization & live $Q_{A \to B}(t)$ telemetry), and batch `mooringProbes`.
- **Headless Gate:** Analytical multi-harmonic superposition `<= 1e-14`; river mass balance $\Delta V = \int Q(t)\,dt$ to `<= 1e-12` in ADI & RK2; hydrostatic inverted barometer shift $\Delta\eta = -\Delta p / (\rho_0 g)$ within `< 1%`; flux-box antisymmetry `<= 1e-12` & discrete divergence closure `< 5%`; zero heap allocation when disabled.

### Epic E5.2 (Wave 5C): Native MOHID ZIP Bundle Importer (Browser UI + `shel-lab` CLI)
- **Status:** `Verified` (`23/23` Web-Lab Vitest files / `183/183` tests; `tsc --noEmit` + `vite build` clean; `11/11` `shel-lab-cli` tests; real `Litter_Beaching.zip` & `Coastal3D_Operational.zip` `shel-lab run --mohid-zip` gates `unstable: false`)
- **Scope:** Implemented zero-dependency Browser & CLI ZIP unpackers (`zipReader.ts` + `node:zlib`), `EnterData` CP1252/UTF-8 parser (`enterData.ts`), zero-transpose `<BeginGridData2D>` loader (`COORD_TIP` deg→m, `<BeginXX>`/`<BeginYY>` averaging, quasi-1D strip padding), `<begingauge>`, `<BeginTimeSerie>`, `<begindischarge>`, `<beginpolygon>`, `TIME_SERIE_LOCATION`, mandatory ADI/explicit CFL guard, UI Dropzone (`MohidImporterPanel.tsx` wired into `PresetGallery` + `registerExtensions.ts`), and `shel-lab import-mohid` / `shel-lab run --mohid-zip`.
- **Headless Gate:** Automated import + WASM execution of real `Mohid/Samples/Litter_Beaching` (`10×4` padded, `dt=100s` guarded from `360s`, `wet/dry`, `600`-pt tidal series, `4495 steps/s`, `unstable: false`) and `Mohid/Samples/Coastal3D_Operational` (`232×305`, `38,756` underwater cells, `dt=30s`, `CFL=6.17` ADI, `63` Cartesian layers flagged `3d_stage2_deferred`, `36.2 steps/s`, `24.77 MB` heap, `unstable: false`).

### Epic E6.0 (Wave 6): Multi-Tracer Transport & Pelagic Biogeochemistry (`ModuleWaterQuality`)
- **Status:** `Verified` (`56/56` `cargo test --release` incl. `4/4` golden parity `<= 8.7e-15` & `6/6` `water_quality_tests`; `wasm-pack` clean; Tier 3 `.wasm` gate `2,173.1 steps/s`, `nRel = 3.07e-14`, `pRel = 3.09e-14`, all 14 packed fields `60..=73` finite; `23/23` Web-Lab Vitest / `183/183` tests + `vite build` clean; `11/11` `shel-lab-cli` tests)
- **Scope:** Implemented `multi_tracer.rs` ($N$ coupled scalars sharing a single $O(1)$ scratch workspace with boundary-aware zero-flux closed walls & zero-gradient Neumann open boundaries in `tracer.rs`) and `water_quality.rs` (14-species `ModuleWaterQuality` pelagic ODEs: Salinity, Temperature, DO, BOD, $\text{NH}_4$, $\text{NO}_2$, $\text{NO}_3$, PON, DON, $\text{PO}_4$, POP, DOP, Phytoplankton, Zooplankton; Beer–Lambert + Steele light extinction; Thornton–Lessem temperature curve; Weiss $\text{O}_2$ saturation & Banks reaeration; 3-stage Shu–Osher positivity-preserving SSP-RK3 kinetics; `pack_field_f32(60..=73)` & `water_quality_telemetry_json()`).
- **Headless Gate:** Exact closed-basin total N & P conservation (`<= 3.1e-14`), strict $C_m \ge 0$ positivity, 3rd-order Bateman nitrification chain & Streeter–Phelps DO sag analytical match, sunlit coastal bloom + hypoxic denitrification + conservative river nutrient plume, and MOHID `Coastal3D_Operational/WaterQuality_1.dat` parameter parity.

### Epic E7.0 (Wave 7): Cohesive Sediments & `MOHID-Lagrangian` Parity
- **Status:** `Verified` (`65/65` `cargo test --release` incl. `4/4` golden parity `<= 8.7e-15` & `7/7` `sediment_lagrangian_tests`; `wasm-pack` clean; Tier 3 `.wasm` gate: Krone mass drift `9.93e-16` & analytical match `1.59e-15`, full coupled ADI+WQ+Sediments+Benthic SOD+Lagrangian Oil throughput `726.4 steps/s` on `24×16`, all 5 packed fields `80..=84` finite; `23/23` Web-Lab Vitest / `183/183`+ tests + `tsc --noEmit` + `vite build` clean; `11/11` `shel-lab-cli` tests)
- **Scope:** Implemented `sediments.rs` (`ModuleInterfaceSedimentWater` / `ModuleSedimentQuality`: bed shear $\tau_b = \rho_0 C_d |\mathbf{u}|^2$, exact analytical exponential Krone deposition, supply-limited Partheniades erosion, flocculation/hindered settling $w_s(C)$, conservative periodic/closed-wall MUSCL-TVD transport, cell-local SPM turbidity feedback into Beer–Lambert $k_e$, temperature/$\text{O}_2$-regulated benthic SOD/$\text{NH}_4$/oxic–anoxic $\text{PO}_4$ fluxes, packed fields `80..=84` & `sediment_telemetry_json()`) and extended `drifters.rs` (`ModuleLagrangianGlobal` / `ModuleOil_0D`: deterministic SplitMix64 + Box–Muller 3D turbulent random walk with reflective $z \in [-H, 0]$, buoyancy/settling, windage leeway, beaching & resuspension, 1st-order $T_{90}$ mass decay, Fingas/Mackay oil evaporation, emulsification & dispersion, `lagrangian_telemetry_json()`). Also fixed periodic E–W boundary fluxes in `adi.rs` and `tracer.rs`.
- **Headless Gate:** Water+bed sediment mass conservation (`9.93e-16 <= 1e-13`), exponential settling $C(t) = C_0 e^{-w_s t / H}$ exact match (`1.59e-15 <= 1e-13`), supply-limited Partheniades erosion (`M_b >= 0`), benthic–pelagic SOD/nutrient/anoxic/turbidity coupling, $N = 2000$ 3D Brownian dispersion variance $\langle \Delta x^2 \rangle = 2 K_h t$ convergence + vertical reflection, windage/beaching/resuspension, $T_{90}$ decay (`<= 1e-13`) & Mackay oil weathering.

### Epic E8.0 (Wave 8 — Stage 2): Full 3D Hydrostatic, CSR Active-Water Packing & Mixed Precision
- **Status:** `NEXT` (depends on E5.2, E6.0, E7.0)
- **Scope:** Activate `Stage2ConfigV3`: CSR active-water column table (`col_offset: Vec<u32>`, `col_nz: Vec<u16>`, column-first in $z$), monomorphized `Core3D<B: BulkFloat>` (`mixed_f64_f32` default / `strict_f64` oracle, density anomaly $\rho' = \rho - \rho_0$), barotropic/baroclinic mode-splitting, 1D implicit vertical Thomas diffusion, Pacanowski–Philander & GOTM closures, `+simd128` + `wasm-bindgen-rayon`.
- **Headless Gate:** 1D vertical diffusion Gaussian match, Ekman spiral analytical match, `512×512×30` coastal 3D fits inside `~250 MB` on `wasm32`, and `mixed_f64_f32` vs `strict_f64` $L_{2,\text{rel}} \le 10^{-5}$ with volume drift $\le 10^{-13}$.
