# Step-1 Delta Debug

## MATLAB vs Python delta parity (0->1)

- `eta` align=native norm=demean full(L_inf=1.441e-12, L2_rel=1.000e+00, bias=-8.751e-30) interior(L2_rel=1.000e+00) boundary(L2_rel=1.000e+00)
- `u` align=transpose norm=raw full(L_inf=1.959e-14, L2_rel=5.216e-11, bias=3.448e-33) interior(L2_rel=1.236e-16) boundary(L2_rel=0.000e+00)
- `v` align=transpose norm=raw full(L_inf=1.959e-14, L2_rel=5.216e-11, bias=0.000e+00) interior(L2_rel=1.236e-16) boundary(L2_rel=0.000e+00)

## MATLAB vs Python RHS terms at step 1

- `rhs_eta` align=native full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_pg` align=transpose full(L_inf=9.793e-13, L2_rel=5.214e-11, bias=-2.263e-31) interior(L2_rel=1.007e-16) boundary(L2_rel=1.000e+00)
- `rhs_u_adv` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_visc` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_fric` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_wind` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_total` align=transpose full(L_inf=9.793e-13, L2_rel=5.214e-11, bias=-2.263e-31) interior(L2_rel=1.007e-16) boundary(L2_rel=1.000e+00)
- `rhs_v_pg` align=transpose full(L_inf=9.793e-13, L2_rel=5.214e-11, bias=0.000e+00) interior(L2_rel=1.007e-16) boundary(L2_rel=1.000e+00)
- `rhs_v_adv` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_visc` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_fric` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_wind` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_total` align=transpose full(L_inf=9.793e-13, L2_rel=5.214e-11, bias=0.000e+00) interior(L2_rel=1.007e-16) boundary(L2_rel=1.000e+00)

## Python RHS term RMS at step 0

- `rhs_eta_rms`: 0.000e+00
- `U terms`: PG=1.987e-03, Adv=0.000e+00, Visc=0.000e+00, Fric=0.000e+00, Wind=0.000e+00, Total=1.987e-03
- `V terms`: PG=1.987e-03, Adv=0.000e+00, Visc=0.000e+00, Fric=0.000e+00, Wind=0.000e+00, Total=1.987e-03

## Python internal consistency check (predicted step1 vs actual step1)

- `eta_pred_l2_rel`: 0.000e+00
- `u_pred_l2_rel`: 0.000e+00
- `v_pred_l2_rel`: 0.000e+00
