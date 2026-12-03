# Python Port Mitigation Plan — MATLAB Parity Gaps

Created: 2026-02-17  
Updated: 2026-02-21  
Status: IMPLEMENTATION COMPLETE, CALIBRATION PENDING

## Scope

This plan mitigates the `MISSING` and `RISK` findings in the parity inventory at `docs/aibrain/matlab_python_port_inventory.md`.

Primary MATLAB reference order for parity decisions:

1. `src/matlab/model_handles/`
2. `src/matlab/model/model_handles.m`
3. `src/matlab/model/*` refactor paths (advisory only)

## What is already done

- Core leapfrog/Asselin conservative stepping fixes were completed in earlier waves.
- Stencil boundary averaging and key time-level wiring issues were fixed.
- Baseline test suite currently passes with expected skips.

## Remaining risk-driven backlog

| Priority | Theme                          | Inventory links                                                 | Current risk                                | Target outcome                                                                          |
| -------- | ------------------------------ | --------------------------------------------------------------- | ------------------------------------------- | --------------------------------------------------------------------------------------- |
| P0       | Tracer parity completion       | `ComputeTracer_FT`, `ComputeSpaceT_UP_U`, `ComputeFaceFluxT_UP` | Missing solver path                         | MATLAB-faithful tracer advection-diffusion with adaptive `dttr`                         |
| P1       | Bathymetry semantics parity    | `makeisland`, `makestep`, `makeGeostLevelFromU`                 | Domain geometry drift                       | Initial-condition outputs match MATLAB behavior for same config                         |
| P1       | Forcing/friction parity        | `bottomstress`, `windstress`                                    | Physics mismatch in stress terms            | Correct log-law bottom stress and MATLAB-style wind drag law integrated in momentum RHS |
| P2       | Open boundary numerical parity | `ComputeOB_U`                                                   | Behaviorally close, not proven equivalent   | Side-by-side regression parity on radiative/Flather cases                               |
| P3       | Diagnostics parity tightening  | `ComputeDiagnostics`, `computePotentialVorticity_w`             | Partial differences at boundaries/integrals | Field/integral diagnostics within parity tolerances                                     |
| P3       | Cleanup correctness debt       | `advection_upwind.py` typo risk                                 | Potential latent bug                        | Corrected scheme or explicitly deprecated module                                        |

## Execution plan by workstream

### Workstream A — Tracer solver parity (P0)

Deliverables:

- Implement MATLAB-equivalent flux-face function (Python counterpart to `ComputeFaceFluxT_UP`).
- Implement upwind tracer spatial operator (counterpart to `ComputeSpaceT_UP_U`).
- Implement full tracer time update with adaptive tracer timestep (`ComputeTracer_FT` behavior), including mask handling.
- Wire tracer update into runtime loop with deterministic scheduling against momentum step.

Acceptance criteria:

- No tracer placeholders remain in production path.
- Tracer conservation and positivity behavior are validated in closed-box tests.
- Parity test against MATLAB tracer case passes within tolerance.

### Workstream B — Initial conditions and geometry parity (P1)

Deliverables:

- Update island bathymetry so MATLAB land semantics are selectable (negative depth/masking-compatible mode).
- Replace vertical step shelf implementation with slanted MATLAB criterion equivalent to `j < 0.9*i + j0` (in consistent Python indexing).
- Implement optional `makeGeostLevelFromU` equivalent for Taylor-style geostrophic level initialization.

Acceptance criteria:

- Masked area fraction, shoreline geometry, and step/island footprints match MATLAB reference for canonical test cases.
- Initial eta/u/v fields for geostrophic and Taylor cases match expected MATLAB patterns.

### Workstream C — Forcing/friction parity (P1)

Deliverables:

- Implement MATLAB-compatible bottom stress law (log-layer `cd` with roughness `lb` and `karman`, plus limiter behavior parity).
- Implement MATLAB piecewise wind-drag coefficient formulation and integrate into conservative momentum RHS path.
- Add configuration flags to select strict MATLAB stress law vs existing simplified modes.

Acceptance criteria:

- Momentum tendency decomposition tests show stress-term parity against MATLAB snapshots.
- Energy dissipation trends match MATLAB in friction-enabled benchmarks.

### Workstream D — Boundary-condition parity (P2)

Deliverables:

- Validate and align radiative/Flather updates against MATLAB two-pass boundary treatment behavior.
- Add explicit parity cases for each side and mixed-side boundary configuration.

Acceptance criteria:

- Boundary reflection/error metrics are within tolerance in one-sided and mixed BC scenarios.

### Workstream E — Diagnostics parity and cleanup (P3)

Deliverables:

- Tighten PV boundary denominator logic to mirror MATLAB corner/edge rules.
- Add missing integrated diagnostics where needed (e.g., momentum component trends/EKE parity details).
- Fix or deprecate `advection_upwind.py` formula risk.

Acceptance criteria:

- Diagnostics parity report shows all core fields/integrals in expected tolerance envelopes.

## Test and validation matrix

For each workstream, execute in this order:

1. Unit tests for the modified operator/module.
2. Focused integration tests for one canonical scenario.
3. Parity test against MATLAB snapshot baselines.
4. Existing broader Python suite.

Required new/updated test groups:

- Tracer: upwind flux operator, adaptive `dttr`, mass behavior.
- Bathymetry: geometry/mask parity fixtures for island and step.
- Stress terms: bottom/wind tendency numeric checks.
- Boundaries: radiative and Flather side-by-side cases.
- Diagnostics: curl/shear/PV boundary behavior and integrated quantities.

## Milestones and sequencing

1. Milestone M1: Workstream A complete (highest scientific gap)
2. Milestone M2: Workstreams B + C complete (physics parity)
3. Milestone M3: Workstream D complete (boundary robustness)
4. Milestone M4: Workstream E complete + final parity report

## Task tracking table

| ID  | Task                                       | Owner   | Status | Notes                                                                             |
| --- | ------------------------------------------ | ------- | ------ | --------------------------------------------------------------------------------- |
| A1  | Implement tracer face flux operator        | Copilot | DONE   | Implemented in `solvers/tracer/core.py::compute_face_flux_t_up`                   |
| A2  | Implement tracer upwind spatial operator   | Copilot | DONE   | Implemented in `solvers/tracer/core.py::compute_space_t_up_u`                     |
| A3  | Implement full tracer FT step + scheduling | Copilot | DONE   | `compute_tracer_ft` added and wired in `model_runner.py`                          |
| B1  | Island land-semantics parity mode          | Copilot | DONE   | Default `matlab_land` mode + legacy `shoal` mode retained                         |
| B2  | Slanted step bathymetry parity             | Copilot | DONE   | MATLAB-slanted criterion implemented; legacy vertical mode kept                   |
| B3  | Geostrophic level-from-U initializer       | Copilot | DONE   | Optional `makeGeostrophicLevelFromU`-equivalent added to initial-state builder    |
| C1  | Bottom stress log-law + limiter            | Copilot | DONE   | MATLAB-style log-law stress + non-reversal limiter wired in conservative RHS path |
| C2  | Wind stress MATLAB drag law integration    | Copilot | DONE   | MATLAB piecewise `Cd(U)` law wired with config-selectable RHS forcing            |
| D1  | OB parity harness and calibration          | Copilot | DONE   | Added MATLAB open-boundary numerics mode + focused parity harness tests           |
| E1  | PV boundary denominator parity             | Copilot | DONE   | MATLAB corner/edge W-grid depth normalization + F→T interpolation parity implemented |
| E2  | Upwind module typo cleanup/deprecation     | Copilot | DONE   | Corrected second-order stencil and added deprecation warning + focused tests      |

## Next phase (recommended)

Phase goal: promote remaining inventory `PARTIAL` entries to `OK` via snapshot calibration.

Execution artifact:

- `docs/aibrain/snapshot_calibration_checklist.md`

Definition of done for this phase:

- Every remaining `PARTIAL` row has at least one MATLAB↔Python calibrated scenario.
- Scenario summaries are archived under `docs/aibrain/calibration/<scenario_id>/`.
- Inventory statuses are updated to `OK` where thresholds are met.

## Latest execution notes (2026-02-21)

- Implemented tracer parity core operators:
    - `compute_face_flux_t_up`
    - `compute_space_t_up_u`
    - `tracer_tendency`
    - `compute_tracer_ft`
- Wired tracer scheduling into `ModelRunner` with adaptive `dttr` logic and tracer BC application.
- Added tracer-focused tests in `tests/python/test_tracer_ft_parity.py`.
- Tracer-focused test run is green.

## Latest execution notes (2026-02-21, M2 partial)

- Implemented B2: `StepBathymetry` now defaults to MATLAB-slanted geometry (`matlab_slanted`) and keeps legacy `vertical` mode.
- Implemented B1: `IslandBathymetry` now defaults to MATLAB-style negative-land sentinel (`matlab_land`) and keeps legacy `shoal` mode.
- Updated `ModelState.set_bathymetry` to derive land mask from raw bathymetry before depth clamping, preserving negative-depth land semantics.
- Added parity tests in `tests/python/test_bathymetry_parity.py`; focused initial-condition/state test batch is green.

## Latest execution notes (2026-02-21, M2 B3)

- Implemented optional MATLAB-like `makeGeostLevelFromU` equivalent in `initial_conditions/factory.py`.
- Added opt-in config flags (`make_geostrophic_level_from_u` / `make_level_from_u`) with support at velocity and global config levels.
- Added builder tests validating level reconstruction activation behavior in `tests/python/test_initial_state_builder.py`.

## Latest execution notes (2026-02-21, C1)

- Implemented MATLAB-style `bottomstress` log-law in `solvers/momentum/friction.py` with configurable `lb` and `karman`.
- Implemented MATLAB non-reversal limiter (`(RHS - stress)/RHS > 0` keep subtraction, else clamp RHS to zero).
- Integrated log-law stress and limiter in `solvers/common/ministep.py` conservative momentum RHS path for both U and V equations.
- Added config threading for strict mode selection via `model.bottom_stress_scheme` (`linear`/`loglaw`) and parameters `bottom_roughness_length`/`lb`, `karman_constant`/`karman`.
- Added focused tests in `tests/python/test_bottomstress_parity.py`; targeted friction/ministep test batch is green.

## Latest execution notes (2026-02-21, C2)

- Implemented MATLAB wind stress piecewise drag law in `forcings/surface/wind.py::wind_stress_matlab`.
- Added solver integration path in `solvers/common/ministep.py` under `wind_stress_scheme="matlab"`.
- Wired config threading through `stepper.py` and `leapfrog.py`:
    - `model.wind_stress_scheme` (`none`/`matlab`)
    - `model.uwind`, `model.vwind`
    - `model.rho0`, `model.rho_air`
- Added focused tests:
    - `tests/python/test_forcings.py` (piecewise low/high-speed branches)
    - `tests/python/test_windstress_rhs_parity.py` (U/V momentum forcing activation)
- Focused parity test batch (forcings + wind RHS + bottomstress) is green.

## Latest execution notes (2026-02-21, D1)

- Implemented config-selectable MATLAB open-boundary numerics mode (`open_boundary_numerics="matlab"`) in side BC dispatch.
- Added MATLAB-mode radiative eta boundary update (pointwise `sqrt(g*H)` and MATLAB sign convention) in `boundary_conditions/waterlevel/strategies.py`.
- Added MATLAB-mode Flather normal velocity formula (`±sqrt(g/H)*eta`) in `boundary_conditions/momentum/strategies.py`.
- Implemented MATLAB `radiatetan` tangential radiative branch for both `radiative` and `flather` normal modes via `open_boundary_radiative_tangential`.
- Threaded `open_boundary_numerics` through both `explicit_step_with_config` and `leapfrog_step_with_config` side-BC application paths.
- Threaded `open_boundary_radiative_tangential` through both side-BC application paths.
- Added focused harness tests in `tests/python/test_bc_open_boundary_matlab_mode.py`.
- Boundary-focused validation batch is green.

## Latest execution notes (2026-02-21, E1)

- Replaced simplified PV diagnostic (`(ζ_T + f)/H`) with MATLAB-style workflow in `diagnostics/pv.py`:
    - build corner-grid `curl_w`
    - apply corner/edge/interior depth denominator rules on W-grid
    - interpolate W→T with 4-corner averaging and T-mask
- Added focused PV parity tests in `tests/python/test_pv_boundary_denominator_parity.py`.
- Updated PV-related regression tolerances to reflect MATLAB boundary-denominator behavior:
    - `tests/python/test_fidelity_checklist.py`
    - `tests/python/test_potential_enstrophy_conservation.py`
- Diagnostics-focused test batch is green.

## Latest execution notes (2026-02-21, E2)

- Corrected `solvers/momentum/advection_upwind.py` second-order stencil terms (fixed duplicated neighbor indices).
- Added `DeprecationWarning` to discourage accidental production use until full integration validation is completed.
- Expanded focused operator tests in `tests/python/test_advanced_operators.py` to verify both positive and negative velocity branches against explicit stencil formulas.
- Upwind-focused test batch is green.

## Latest execution notes (2026-02-21, D-OB follow-up / IC-G)

- IC-G (`taylor-geoIC`) calibration pipeline executed with Octave + Python artifacts under `docs/aibrain/calibration/IC-G/`.
- Initialization parity objective is satisfied:
    - `docs/aibrain/calibration/IC-G/comparison_summary_step0.md` shows full PASS for `eta/u/v/H` at step 0.
- Identified and fixed two boundary-solver parity defects affecting post-init dynamics:
    1. Radiative momentum in MATLAB mode was applying legacy Sommerfeld normal updates in Python; corrected to MATLAB behavior (normal momentum no-op unless `open_boundary_radiative_tangential=true`).
    2. Uniform fallback BC path was forcing `closed` in radiative/flather side configurations; corrected by routing uniform phase to `radiative` (no-op) and relying on side-specific BC application.
- Added explicit staggered mask threading into leapfrog/ministep path (`mask_u/mask_v`) and used masks in momentum RHS assembly to improve wet/dry-face parity.
- Current IC-G status:
    - Step 0/1 now pass strongly for `eta/u/v/H`.
    - Later-step drift remains (notably `v` boundary behavior), so D-OB row remains calibration-pending for dynamic multi-step tolerance.

## Latest execution notes (2026-02-21, D-OB follow-up / IC-G, iteration 2)

- Localized first significant post-step-1 mismatch to `v` on south/north boundary rows at step 50 (MATLAB remains zero there; Python had drift).
- Fixed conservative velocity time update in `solvers/common/ministep.py` to mirror MATLAB `ComputeTimeU_FT` behavior:
    - update interior faces only,
    - preserve boundary faces from current level,
    - apply staggered face masks on updated interior values.
- Fixed leapfrog side-BC time-level wiring in `solvers/time/leapfrog.py` for MATLAB parity:
    - side BCs now use effective `2*dt` in leapfrog,
    - `eta_old` passed as `n-1` (`eta_nm1`) instead of `n`,
    - boundary wave speed depth now uses `H_old` (`n-1`) in MATLAB mode.
- Re-ran IC-G (`python_config.yaml`) and regenerated comparison report:
    - Steps 0, 1, 10, 50: full PASS for `eta/u/v/H`.
    - Step 100: `eta/u/H` PASS; only `v` remains slightly above threshold (`interior L2_rel = 5.927e-04`, threshold `1e-04`).
- Net effect: major D-OB dynamic parity improvement with boundary `v` failure mode removed (`boundary L2_rel` now `0.0` at steps 50/100), but D-OB is still not yet promotable to `OK` due a small late-time interior `v` residual.

## Latest execution notes (2026-02-21, D-OB follow-up / IC-G, iteration 3)

- Updated calibration tracker row in `snapshot_calibration_checklist.md`:
    - `D-OB` moved from `TODO` to `WIP` with current near-pass status.
- Added two additional MATLAB-parity refinements and revalidated IC-G:
    1. MATLAB-mode eta BCs now accept/use staggered boundary masks (`mask_u/mask_v`) when provided.
    2. Side-BC application order now mirrors MATLAB two-pass behavior (`south/north` then `west/east`) to match corner overwrite order.
- Re-ran full IC-G parity after both refinements; headline metrics are unchanged from iteration 2:
    - Steps 0/1/10/50: full PASS for `eta/u/v/H`.
    - Step 100: only `v` fails (`interior L2_rel = 5.927e-04`), boundary remains PASS.
- Residual localization at step 100:
    - dominant points are near-boundary interior rows (e.g., rows adjacent to south/north, not on boundary rows),
    - max absolute point error remains small (`~3.8e-06`) but sufficient to exceed strict relative threshold for `v`.
- Increment check (`99->100`) indicates residual is inherited rather than newly introduced at the last step:
    - step 99 `v` interior relative mismatch is already at `~5.93e-04`,
    - `99->100` increment mismatch remains much smaller (max `~1.5e-07`).
- Added focused residual artifact:
    - `docs/aibrain/calibration/IC-G/residual_v100_debug.md` (ring-wise localization of step-100 `v` error).
- Next focus for final residual:
    - compare near-boundary interior `v` strip tendencies (`rhs_v_pg/adv/visc`) at late time in a dedicated step-100 debug harness,
    - target only the first operator term that departs in rows adjacent to open boundaries.

## Latest execution notes (2026-02-22, D-OB follow-up / IC-G, iteration 4)

- Added late-step attribution harness:
    - `devops/scripts/debug_late_step_v_terms.py`
    - output artifact: `docs/aibrain/calibration/IC-G/step100_v_terms_debug.md`.
- Re-ran IC-G and regenerated `comparison_summary.md` after targeted operator experiments.
- Findings:
    - residual pattern remains unchanged (step-100 `v` interior `L2_rel = 5.927e-04`, boundary `L2_rel = 0.0`),
    - near-boundary interior rings remain dominant,
    - attempted diffusion/advection symmetry tweaks did not reduce the final residual and were reverted.
- Current status remains:
    - steps 0/1/10/50: PASS for `eta/u/v/H`,
    - step 100: only `v` fails threshold.

## Latest execution notes (2026-02-22, D-OB follow-up / IC-G, iteration 5)

- Applied strict transpose mirror for `v` operator path in Python:
    - `Av` now assembled from transposed `_advection_u` call,
    - `dV_visc` now assembled from transposed `_conservative_laplacian_u` call.
- Re-ran IC-G and regenerated comparison summary.
- Outcome: no metric change on the residual target.
    - Step-100 `v` interior remains `L2_rel = 5.927e-04`, boundary remains `0.0`.
- Interpretation:
    - `v` advection/diffusion transpose asymmetry is not the active source of the remaining late-time drift.
