# Snapshot Comparison Summary

- MATLAB snapshots: `docs/aibrain/calibration/C-SU/matlab`
- Python snapshots: `docs/aibrain/calibration/C-SU/python`
- Steps: `[0, 1, 10, 50, 100]`

## Thresholds

- Interior `L2_rel <= 0.0001`
- Boundary `L2_rel <= 0.0005`

## Step 0
- `eta` [PASS] align=native norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=-3.695e-32) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 1
- `eta` [PASS] align=native norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=-3.695e-32) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=1.735e-18, L2_rel=5.476e-18, bias=2.468e-21) interior(L2_rel=5.476e-18) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=1.735e-18, L2_rel=5.476e-18, bias=2.468e-21) interior(L2_rel=5.476e-18) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 10
- `eta` [PASS] align=transpose norm=demean full(L_inf=2.177e-17, L2_rel=2.961e-15, bias=-2.281e-21) interior(L2_rel=3.143e-15) boundary(L2_rel=9.038e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=2.776e-17, L2_rel=8.502e-17, bias=2.961e-19) interior(L2_rel=8.502e-17) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=2.776e-17, L2_rel=1.186e-16, bias=0.000e+00) interior(L2_rel=1.186e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=6.789e-18, bias=0.000e+00) interior(L2_rel=7.177e-18) boundary(L2_rel=0.000e+00)

## Step 50
- `eta` [PASS] align=transpose norm=demean full(L_inf=1.874e-16, L2_rel=1.085e-15, bias=-1.236e-18) interior(L2_rel=1.228e-15) boundary(L2_rel=3.787e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=2.776e-16, L2_rel=2.421e-16, bias=1.935e-18) interior(L2_rel=2.421e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=2.082e-16, L2_rel=4.157e-16, bias=-3.874e-19) interior(L2_rel=4.157e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=2.717e-17, bias=-7.785e-18) interior(L2_rel=2.687e-17) boundary(L2_rel=2.964e-17)

## Step 100
- `eta` [PASS] align=transpose norm=demean full(L_inf=3.192e-16, L2_rel=6.901e-16, bias=-7.451e-18) interior(L2_rel=7.713e-16) boundary(L2_rel=3.489e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=5.551e-16, L2_rel=9.723e-16, bias=-1.065e-18) interior(L2_rel=9.723e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=4.441e-16, L2_rel=4.559e-16, bias=-4.817e-18) interior(L2_rel=4.559e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=3.263e-17, bias=0.000e+00) interior(L2_rel=3.449e-17) boundary(L2_rel=0.000e+00)

## Overall

- Status: `PASS`

## RHS Term-Breakdown Parity (Python vs Octave `terms_for_step_*.mat`)

Preset configuration: `geobump2.mat` with `wind=1 (uwind=8.0, vwind=8.0, rho0=1033.0, rho_air=1.225)`, `Nu=100.0`, `coriolis=1 (f=1.01e-4)`, `pressure=1`, `bottom=0`, radiative open boundaries (`flather=1`, `radiatelevel=1`, `radiatetan=1`).

| Term | Step 1 `L2_rel` | Step 10 `L2_rel` | Step 50 `L2_rel` | Step 100 `L2_rel` | Status |
|---|---:|---:|---:|---:|---|
| `rhs_eta` (full) | `0.000e+00` | `8.188e-15` | `1.561e-14` | `2.265e-14` | PASS |
| `rhs_u_pg` (int) | `6.274e-17` | `9.947e-15` | `2.291e-14` | `9.101e-15` | PASS |
| `rhs_u_adv` (int) | `0.000e+00` | `1.203e-15` | `2.101e-15` | `2.366e-15` | PASS |
| `rhs_u_visc` (int) | `0.000e+00` | `1.269e-15` | `3.094e-15` | `5.739e-15` | PASS |
| `rhs_u_cor` (int) | `0.000e+00` | `1.268e-16` | `2.440e-16` | `2.723e-16` | PASS |
| `rhs_u_wind` (int) | `0.000e+00` | `0.000e+00` | `2.567e-17` | `2.007e-17` | PASS |
| `rhs_u_total` (int) | `4.278e-18` | `2.338e-16` | `1.326e-14` | `7.238e-15` | PASS |
| `rhs_v_pg` (int) | `6.274e-17` | `6.837e-15` | `7.336e-15` | `8.599e-15` | PASS |
| `rhs_v_adv` (int) | `0.000e+00` | `1.298e-15` | `4.183e-15` | `2.819e-15` | PASS |
| `rhs_v_visc` (int) | `0.000e+00` | `1.179e-15` | `8.641e-15` | `4.032e-15` | PASS |
| `rhs_v_cor` (int) | `0.000e+00` | `1.166e-16` | `1.769e-16` | `5.226e-16` | PASS |
| `rhs_v_wind` (int) | `0.000e+00` | `0.000e+00` | `1.711e-17` | `2.637e-17` | PASS |
| `rhs_v_total` (int) | `4.278e-18` | `6.253e-16` | `2.348e-15` | `5.832e-15` | PASS |

### Notes on Upstream 2010 MATLAB `bottom=1` Runtime Bug

- In unmodified `src/matlab/model_handles/bottomstress.m:7` (and `src/matlab/model/model_handles.m:1239`), the quadratic log-law drag coefficient writes `karman / log((H + lb) / lb)` instead of element-wise `./`, which raises `operator /: nonconformant arguments` in Octave whenever `bottom=1` on a 2D array `H`.
- Therefore the live Octave ↔ Python `C-SU` snapshot run sets `bottom=0` (keeping `wind=1`, `Nu=100`, `coriolis=1`, `pressure=1` active), while Python's log-law bottom stress (`bottomstress_loglaw`) and non-reversing limiter (`apply_nonreversing_bottomstress_limiter`) are independently verified against the element-wise MATLAB formula in `tests/python/test_bottomstress_parity.py`.
