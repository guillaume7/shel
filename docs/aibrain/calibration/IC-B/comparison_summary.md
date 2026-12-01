# Snapshot Comparison Summary

- MATLAB snapshots: `docs/aibrain/calibration/IC-B/matlab`
- Python snapshots: `docs/aibrain/calibration/IC-B/python`
- Steps: `[0, 1, 10, 50, 100]`

## Thresholds

- Interior `L2_rel <= 0.0001`
- Boundary `L2_rel <= 0.0005`

## Step 0
- `eta` [PASS] align=native norm=demean full(L_inf=1.084e-19, L2_rel=8.425e-18, bias=-9.675e-22) interior(L2_rel=8.462e-18) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 1
- `eta` [PASS] align=native norm=demean full(L_inf=1.084e-19, L2_rel=8.425e-18, bias=-9.675e-22) interior(L2_rel=8.462e-18) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=5.421e-20, L2_rel=1.236e-16, bias=0.000e+00) interior(L2_rel=1.236e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=5.421e-20, L2_rel=1.236e-16, bias=0.000e+00) interior(L2_rel=1.236e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 10
- `eta` [PASS] align=native norm=demean full(L_inf=1.084e-19, L2_rel=8.965e-18, bias=-1.230e-21) interior(L2_rel=9.006e-18) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=2.168e-19, L2_rel=8.642e-17, bias=0.000e+00) interior(L2_rel=8.642e-17) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=2.168e-19, L2_rel=8.642e-17, bias=0.000e+00) interior(L2_rel=8.642e-17) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 50
- `eta` [PASS] align=native norm=demean full(L_inf=1.301e-18, L2_rel=2.051e-16, bias=-1.246e-20) interior(L2_rel=2.076e-16) boundary(L2_rel=0.000e+00)
- `u` [PASS] align=transpose norm=raw full(L_inf=1.301e-18, L2_rel=2.454e-16, bias=0.000e+00) interior(L2_rel=2.454e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=1.301e-18, L2_rel=2.454e-16, bias=0.000e+00) interior(L2_rel=2.454e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Step 100
- `eta` [PASS] align=native norm=demean full(L_inf=1.735e-18, L2_rel=3.762e-16, bias=-1.617e-20) interior(L2_rel=3.796e-16) boundary(L2_rel=1.727e-16)
- `u` [PASS] align=transpose norm=raw full(L_inf=2.168e-18, L2_rel=4.690e-16, bias=0.000e+00) interior(L2_rel=4.690e-16) boundary(L2_rel=0.000e+00)
- `v` [PASS] align=transpose norm=raw full(L_inf=2.168e-18, L2_rel=4.690e-16, bias=0.000e+00) interior(L2_rel=4.690e-16) boundary(L2_rel=0.000e+00)
- `H` [PASS] align=native norm=raw full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## Overall

- Status: `PASS`
