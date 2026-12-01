# Snapshot Comparison Summary

- MATLAB snapshots: `docs/aibrain/calibration/T-FT/matlab`
- Python snapshots: `docs/aibrain/calibration/T-FT/python`
- Steps: `[0, 1, 10, 50, 100]`

## Thresholds

- Interior `L2_rel <= 0.0001`
- Boundary `L2_rel <= 0.0005`

## Step 0
- `eta` [PASS] align=native norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=-3.695e-32) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `tracer` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 1
- `eta` [PASS] align=native norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=-3.695e-32) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `tracer` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 10
- `eta` [PASS] align=transpose norm=demean full(L_inf=6.912e-18, L2_rel=1.914e-15, bias=1.223e-21) interior(L2_rel=1.969e-15) boundary(L2_rel=6.546e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=1.041e-17, L2_rel=8.145e-17, bias=-9.870e-21) interior(L2_rel=8.145e-17) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=6.939e-18, L2_rel=1.273e-16, bias=-8.637e-21) interior(L2_rel=1.273e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=6.789e-18, bias=-2.595e-18) interior(L2_rel=7.177e-18) boundary(L2_rel=0.000e+00)
- `tracer` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 50
- `eta` [PASS] align=transpose norm=demean full(L_inf=6.939e-17, L2_rel=1.035e-15, bias=3.959e-19) interior(L2_rel=1.169e-15) boundary(L2_rel=3.754e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=6.939e-17, L2_rel=2.174e-16, bias=-1.382e-19) interior(L2_rel=2.174e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=4.857e-17, L2_rel=3.675e-16, bias=-2.073e-19) interior(L2_rel=3.675e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=1.358e-17, bias=0.000e+00) interior(L2_rel=1.436e-17) boundary(L2_rel=0.000e+00)
- `tracer` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 100
- `eta` [PASS] align=transpose norm=demean full(L_inf=8.847e-17, L2_rel=6.863e-16, bias=2.086e-18) interior(L2_rel=7.698e-16) boundary(L2_rel=3.312e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=1.110e-16, L2_rel=9.047e-16, bias=-9.203e-19) interior(L2_rel=9.047e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=1.249e-16, L2_rel=4.774e-16, bias=1.268e-18) interior(L2_rel=4.774e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=1.518e-17, bias=5.190e-18) interior(L2_rel=1.605e-17) boundary(L2_rel=0.000e+00)
- `tracer` [PASS] align=transpose norm=raw full(L_inf=2.220e-16, L2_rel=6.575e-17, bias=-5.474e-19) interior(L2_rel=6.575e-17) boundary(L2_rel=0.000e+00)

## Overall

- Status: `PASS`
