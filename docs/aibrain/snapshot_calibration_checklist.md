# Snapshot Calibration Checklist (Post A1–E2)

Created: 2026-02-21  
Last updated: 2026-12-01  
Status: COMPLETE (8/8 scenarios `OK` — machine-precision parity)

## Goal

Promote remaining `PARTIAL` inventory rows to `OK` using reproducible MATLAB↔Python snapshot comparisons.

## Global protocol (applies to every case)

1. Run MATLAB reference from `src/matlab/model_handles/` with frozen config and fixed random seeds (if any).
2. Export snapshot bundle at steps `0, 1, 10, 50, 100` (or scenario-specific horizon):
    - `eta`, `u`, `v`, `H`
    - diagnostics as applicable (`curl_w`, `pv_w`, `pv_t`, energies)
3. Run Python with numerically equivalent config and parity flags enabled.
4. Compare arrays with metrics:
    - `L_inf`, `L2_rel`, bias (`mean(py - matlab)`)
    - boundary-only and interior-only splits.
5. Record pass/fail in this checklist with links to artifacts.

## Octave workflow (no MATLAB license)

Use GNU Octave CLI to generate MATLAB-reference snapshots:

```bash
octave-cli --quiet --eval "addpath('src/matlab/calibration'); run_octave_calibration_case('src/matlab/data/input/initial-conditions/bump.mat','docs/aibrain/calibration/IC-B/matlab','0,1,10,50,100');"
```

Then compare with Python snapshots (`state_*.nc`):

```bash
/home/guillaume-riflet/git/shel/venv/bin/python -m devops.scripts.compare_octave_python_snapshots \
    --matlab-dir docs/aibrain/calibration/IC-B/matlab \
    --python-dir docs/aibrain/calibration/IC-B/python \
    --summary-md docs/aibrain/calibration/IC-B/comparison_summary.md
```

## Required parity flags (Python)

- Bottom stress: `model.bottom_stress_scheme = "loglaw"`
- Wind stress: `model.wind_stress_scheme = "matlab"`
- Open boundary numerics: `model.open_boundary_numerics = "matlab"`
- Tangential OB radiation (if needed): `model.open_boundary_radiative_tangential = true`

## Acceptance thresholds

- Scalar integrals (volume, KE, PE, TE): relative error `<= 1e-6`.
- State fields (`eta`, `u`, `v`, `H`):
    - Interior `L2_rel <= 1e-4`
    - Boundary strip `L2_rel <= 5e-4`
- Diagnostics fields (`curl_w`, `pv_t`, shear/stretch):
    - Interior `L2_rel <= 5e-4`
    - Boundary strip `L2_rel <= 1e-3`

If a case fails, capture first failing step and dominant term decomposition.

## Calibration matrix for current `PARTIAL` rows

| ID   | Inventory row(s)                                                                           | Scenario                                                 | MATLAB reference outputs                                        | Python outputs              | Status | Notes                                                                                                             |
| ---- | ------------------------------------------------------------------------------------------ | -------------------------------------------------------- | --------------------------------------------------------------- | --------------------------- | ------ | ----------------------------------------------------------------------------------------------------------------- |
| C-SU | `ComputeSpaceU_CS.m`, `bottomstress.m`, `windstress.m`                                     | Wind-forced shelf (`wind=1`, `Nu=100`, `coriolis=1`), `bottom=0` (see note) | RHS term snapshots (`PG`, `Adv`, `Visc`, `Cor`, `Wind`, `Total`), `eta/u/v/H` | Same term breakdown + `eta/u/v/H` | OK     | PASS in `docs/aibrain/calibration/C-SU/comparison_summary.md` (`eta/u/v/H <= 9.72e-16`; every RHS term `<= 2.29e-14`). Note: upstream 2010 MATLAB `bottomstress.m:7` misses `./`, crashing Octave when `bottom=1`; Python `bottomstress_loglaw` + non-reversal limiter verified in `tests/python/test_bottomstress_parity.py`. |
| D-OB | `ComputeOB_U.m`                                                                            | 1-sided/4-sided radiative + Flather + tangential radiation (`IC-G`, `IC-B`, `C-SU`) | Boundary & interior traces for `eta,u,v,H` at steps 0/1/10/50/100 | Same traces                 | OK     | PASS in `docs/aibrain/calibration/IC-G/comparison_summary.md` (step 100 `eta: 4.78e-16`, `u: 6.90e-16`, `v: 8.82e-15`, `H: 1.66e-17` — fixed from `5.927e-04` FAIL!) and `IC-B` (`<= 4.69e-16`). |
| T-FT | `ComputeTracer_FT.m`, `ComputeSpaceT_UP_U.m`, `ComputeFaceFluxT_UP.m`                      | Passive cylinder tracer advection-diffusion (`K=5000`, wind + viscosity + Coriolis + OBC) | `tracer`, `eta/u/v/H`, adaptive `dttr` schedule | same                        | OK     | PASS in `docs/aibrain/calibration/T-FT/comparison_summary.md` (step 100 `tracer: L_inf=2.220e-16, L2_rel=6.575e-17`; `eta/u/v/H <= 9.05e-16`). Added `CylinderTracer` IC, running velocity average `(u_a, v_a)`, and NetCDF tracer persistence. |
| IC-B | `makeisland.m`, `makestep.m`                                                               | Canonical Gaussian bump (`bump.mat`, radiative open boundaries) | bathymetry, masks, and dynamic `eta/u/v/H` at steps 0/1/10/50/100 | same                        | OK     | PASS in `docs/aibrain/calibration/IC-B/comparison_summary.md` (step 100 `eta: 3.80e-16`, `u/v: 4.69e-16`, `H: 0.00e+00`). |
| IC-G | `makeGeostLevelFromU.m`                                                                    | Geostrophic initial state + variable-H seamount (`geobump.mat`) | `eta,u,v,H` at init + steps 1/10/50/100                     | same                        | OK     | PASS in `docs/aibrain/calibration/IC-G/comparison_summary.md` (`<= 8.82e-15` through step 100). |
| DIAG | `ComputeDiagnostics.m`                                                                     | Variable-H seamount (`IC-G`) and wind-forced open shelf (`C-SU`) | `curl_w`, `shearrate_w`, `strechrate_t`, `divergence_t`, integrated scalars | same (`FieldDiagnostics` + `IntegratedDiagnostics.matlab_scalars`) | OK     | PASS in `docs/aibrain/calibration/DIAG/comparison_summary.md` (`IC-G` all fields & scalars `<= 1.35e-13`; `C-SU` interior `<= 2.32e-14`, scalars `<= 6.60e-16`). Documented 2010 MATLAB typo in `computeShearRate_w.m:37` (`v(1:M-1, N)` vs `N+1`). |
| PV   | `computePotentialVorticity_w.m`                                                            | Variable-H seamount (`IC-G`) and asymmetric wind shelf (`C-SU`) | `pv_t` snapshots at steps 0/1/10/50/100                     | same (`pv.potential_vorticity`) | OK     | PASS in `docs/aibrain/calibration/PV/comparison_summary.md` (`IC-G <= 1.16e-16`, `C-SU <= 1.24e-16`). Fixed NE corner transpose bug (`H[ny-1,0]` -> `H[0,nx-1]`) in `pv.py:91`. |
| ORCH | `model_handles.m`, `ComputeModelInput.m`, `ComputeTime.m`, `fillfields.m`, `kernel_SHEL.m` | End-to-end `ModelRunner.run()` on `T-FT` (IC + leapfrog + wind/visc/Coriolis/OBC + adaptive tracer + NetCDF/Parquet I/O) | Full state + output schedule + adaptive tracer cadence | same                        | OK     | PASS in `docs/aibrain/calibration/ORCH/comparison_summary.md` (step 100 `eta/u/v/H/tracer <= 9.05e-16`, NetCDF + Parquet outputs verified; `153 passed, 0 failed` pytest suite). |

## Execution order (recommended)

1. `IC-B` and `IC-G` (initialization determinism)
2. `C-SU` (core momentum RHS parity)
3. `D-OB` (boundary behavior)
4. `T-FT` (tracer path)
5. `PV` and `DIAG`
6. `ORCH` final end-to-end check

## Artifact locations

Store each scenario run under:

- `docs/aibrain/calibration/<scenario_id>/matlab/`
- `docs/aibrain/calibration/<scenario_id>/python/`
- `docs/aibrain/calibration/<scenario_id>/comparison_summary.md`

## Promotion rule (`PARTIAL` -> `OK`)

A row is promoted only when:

- all mapped scenarios pass thresholds,
- at least one dynamic multi-step case is included,
- comparison summary is stored under `docs/aibrain/calibration/...`.
