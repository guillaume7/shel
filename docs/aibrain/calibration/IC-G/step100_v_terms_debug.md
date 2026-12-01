# Late-step v debug (step 100)

- MATLAB snapshots: `docs/aibrain/calibration/IC-G/matlab`
- Python snapshots: `docs/aibrain/calibration/IC-G/python`
- Python previous step for RHS reconstruction: `99`

## Increment parity (99->100)

- skipped: missing MATLAB snapshot `snapshot_000099.mat`

## Absolute parity (v at step)

- `v absolute` align=transpose L_inf=3.793e-06 L2_rel=5.927e-04 bias=-5.535e-09

## Ring localization (absolute v at step)

- `ring 0` count=174 L_inf=0.000e+00 L2_rel=0.000e+00
- `ring 1` count=166 L_inf=3.793e-06 L2_rel=8.420e-03
- `ring 2` count=158 L_inf=3.248e-06 L2_rel=5.563e-03
- `ring 3` count=150 L_inf=2.897e-06 L2_rel=4.090e-03
- `ring 4` count=142 L_inf=2.607e-06 L2_rel=3.474e-03

## MATLAB vs Python RHS terms for step

- `rhs_v_pg` align=transpose full(L_inf=7.181e-03, L2_rel=9.996e-01) ring1(L_inf=7.181e-03, L2_rel=1.000e+00)
- `rhs_v_adv` align=transpose full(L_inf=4.768e-11, L2_rel=3.291e-04) ring1(L_inf=4.768e-11, L2_rel=6.834e-03)
- `rhs_v_visc` align=transpose full(L_inf=5.974e-11, L2_rel=6.922e-02) ring1(L_inf=1.649e-11, L2_rel=5.935e-01)
- `rhs_v_fric` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00) ring1(L_inf=0.000e+00, L2_rel=0.000e+00)
- `rhs_v_wind` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00) ring1(L_inf=0.000e+00, L2_rel=0.000e+00)
- `rhs_v_total` align=transpose full(L_inf=7.181e-03, L2_rel=1.000e+00) ring1(L_inf=7.181e-03, L2_rel=1.000e+00)

## Python term RMS (from step-1 state)

- `rhs_v_rms`: 9.570e-04
- `v1_pred_rms`: 1.312e-02
- `u1_pred_rms`: 3.006e-02
