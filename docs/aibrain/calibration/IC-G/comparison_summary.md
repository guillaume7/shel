# Snapshot Comparison Summary

- MATLAB snapshots: `docs/aibrain/calibration/IC-G/matlab`
- Python snapshots: `docs/aibrain/calibration/IC-G/python`
- Steps: `[0, 1, 10, 50, 100]`

## Thresholds

- Interior `L2_rel <= 0.0001`
- Boundary `L2_rel <= 0.0005`

## Step 0
- `eta` [PASS] align=transpose norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 1
- `eta` [PASS] align=transpose norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=4.106e-19, L2_rel=0.000e+00, bias=1.084e-19) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 10
- `eta` [PASS] align=transpose norm=demean full(L_inf=2.776e-17, L2_rel=3.717e-17, bias=-2.700e-20) interior(L2_rel=4.038e-17) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=2.082e-17, L2_rel=5.347e-17, bias=7.421e-21) interior(L2_rel=5.615e-17) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=1.660e-17, L2_rel=3.457e-15, bias=4.415e-19) interior(L2_rel=3.457e-15) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=1.965e-18, bias=9.787e-19) interior(L2_rel=4.437e-18) boundary(L2_rel=0.000e+00)

## Step 50
- `eta` [PASS] align=transpose norm=demean full(L_inf=8.327e-17, L2_rel=3.132e-16, bias=-5.780e-19) interior(L2_rel=3.371e-16) boundary(L2_rel=1.096e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=6.245e-17, L2_rel=3.896e-16, bias=5.492e-19) interior(L2_rel=4.090e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=5.832e-17, L2_rel=1.044e-14, bias=6.183e-19) interior(L2_rel=1.044e-14) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=6.212e-18, bias=-3.915e-18) interior(L2_rel=1.331e-17) boundary(L2_rel=2.191e-18)

## Step 100
- `eta` [PASS] align=transpose norm=demean full(L_inf=1.110e-16, L2_rel=4.454e-16, bias=-1.914e-19) interior(L2_rel=4.779e-16) boundary(L2_rel=1.789e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=1.006e-16, L2_rel=6.573e-16, bias=1.121e-18) interior(L2_rel=6.901e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=9.064e-17, L2_rel=8.815e-15, bias=-6.822e-19) interior(L2_rel=8.815e-15) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=transpose norm=raw full(L_inf=1.776e-15, L2_rel=7.351e-18, bias=0.000e+00) interior(L2_rel=1.660e-17) boundary(L2_rel=0.000e+00)

## Overall

- Status: `PASS`
