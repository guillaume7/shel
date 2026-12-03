# Step-1 Delta Debug

## MATLAB vs Python delta parity (0->1)

- `eta` align=transpose norm=demean full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `u` align=transpose norm=raw full(L_inf=3.000e-02, L2_rel=1.000e+00, bias=-1.765e-03) interior(L2_rel=0.000e+00) boundary(L2_rel=1.000e+00)
- `v` align=transpose norm=raw full(L_inf=7.411e-18, L2_rel=0.000e+00, bias=8.576e-20) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)

## MATLAB vs Python RHS terms at step 1

- `rhs_eta` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_pg` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_adv` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_visc` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_fric` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_wind` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_u_total` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_pg` align=transpose full(L_inf=7.159e-03, L2_rel=9.996e-01, bias=1.271e-04) interior(L2_rel=9.995e-01) boundary(L2_rel=1.000e+00)
- `rhs_v_adv` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_visc` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_fric` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_wind` align=transpose full(L_inf=0.000e+00, L2_rel=0.000e+00, bias=0.000e+00) interior(L2_rel=0.000e+00) boundary(L2_rel=0.000e+00)
- `rhs_v_total` align=transpose full(L_inf=7.159e-03, L2_rel=1.000e+00, bias=1.532e-04) interior(L2_rel=1.000e+00) boundary(L2_rel=1.000e+00)

## Python RHS term RMS at step 0

- `rhs_eta_rms`: 4.724e-07
- `U terms`: PG=0.000e+00, Adv=1.974e-08, Visc=0.000e+00, Fric=0.000e+00, Wind=0.000e+00, Total=1.974e-08
- `V terms`: PG=9.573e-04, Adv=0.000e+00, Visc=0.000e+00, Fric=0.000e+00, Wind=0.000e+00, Total=9.573e-04

## Python internal consistency check (predicted step1 vs actual step1)

- `eta_pred_l2_rel`: 0.000e+00
- `u_pred_l2_rel`: 2.425e-01
- `v_pred_l2_rel`: 1.000e+00
