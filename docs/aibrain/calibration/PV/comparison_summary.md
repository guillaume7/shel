# Snapshot Comparison Summary — `PV` (Potential Vorticity)

- Reference MATLAB snapshots:
  - `docs/aibrain/calibration/IC-G/matlab` (variable-H Gaussian seamount + Coriolis + land ring)
  - `docs/aibrain/calibration/C-SU/matlab` (wind-driven geostrophic tilt + viscosity + Coriolis + open boundaries)
- Python implementation under test:
  - `src/python/shel/model/diagnostics/pv.py` (`potential_vorticity`)
- Steps: `[0, 1, 10, 50, 100]`

## Thresholds

- `pv_t`: interior `L2_rel <= 5e-4`, boundary `L2_rel <= 1e-3` (or `L_inf <= 1e-6`).

## Scenario 1: `IC-G` (Variable-H Seamount + Coriolis)

| Step | Field | `L_inf` | Interior `L2_rel` | Boundary `L2_rel` | Status |
|---:|---|---:|---:|---:|---|
| 0 | `pv_t` | `3.388e-21` | `1.020e-16` | `8.292e-17` | PASS |
| 1 | `pv_t` | `3.388e-21` | `1.025e-16` | `8.292e-17` | PASS |
| 10 | `pv_t` | `5.082e-21` | `9.769e-17` | `8.292e-17` | PASS |
| 50 | `pv_t` | `3.388e-21` | `1.086e-16` | `9.361e-17` | PASS |
| 100 | `pv_t` | `3.388e-21` | `1.159e-16` | `9.783e-17` | PASS |

## Scenario 2: `C-SU` (Asymmetric Wind + Coriolis + Open Boundaries)

| Step | Field | `L_inf` | Interior `L2_rel` | Boundary `L2_rel` | Status |
|---:|---|---:|---:|---:|---|
| 0 | `pv_t` | `3.388e-21` | `8.573e-17` | `0.000e+00` | PASS |
| 1 | `pv_t` | `3.388e-21` | `8.953e-17` | `0.000e+00` | PASS |
| 10 | `pv_t` | `3.388e-21` | `1.009e-16` | `1.017e-16` | PASS |
| 50 | `pv_t` | `3.388e-21` | `1.093e-16` | `1.127e-16` | PASS |
| 100 | `pv_t` | `3.388e-21` | `1.240e-16` | `1.035e-16` | PASS |

## Calibration Fix Applied

- `src/python/shel/model/diagnostics/pv.py:91`: fixed the NE corner denominator transpose bug (`H[ny - 1, 0]` → `H[0, nx - 1]`), matching MATLAB `computePotentialVorticity_w.m:35` (`H(M, 1)` transposed from `(x, y)` to `(y, x)`). This reduced `C-SU` step-100 boundary `L2_rel` from `3.055e-04` to `1.035e-16`.
- Updated `tests/python/test_pv_boundary_denominator_parity.py` to enforce the transposed `(y, x)` parity rule.

## Overall

- Status: `PASS`
