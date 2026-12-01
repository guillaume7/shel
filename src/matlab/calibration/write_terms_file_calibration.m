function write_terms_file_calibration(
    output_dir,
    step,
    model_time,
    H,
    H_old,
    eta,
    u,
    u_old,
    v,
    v_old,
    mask,
    mask_u,
    mask_v
)
global dx;
global dy;
global Nu;
global pressure;
global coriolis;
global bottom;
global wind;

terms = struct();
terms.step = step;
terms.time = model_time;

terms.rhs_eta = ComputeContinuity(H, eta, u, v, mask);

state0 = struct();
state0.Nu = Nu;
state0.pressure = pressure;
state0.coriolis = coriolis;
state0.bottom = bottom;
state0.wind = wind;

Nu = 0;
pressure = false;
coriolis = false;
bottom = false;
wind = false;

rhs_u_adv = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
rhs_v_adv = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';

pressure = true;
rhs_u_pg_mode = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
rhs_v_pg_mode = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';
pressure = false;

if state0.Nu ~= 0
    Nu = state0.Nu;
    rhs_u_visc_mode = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
    rhs_v_visc_mode = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';
else
    rhs_u_visc_mode = rhs_u_adv;
    rhs_v_visc_mode = rhs_v_adv;
end
Nu = 0;

if state0.coriolis
    coriolis = true;
    rhs_u_cor_mode = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
    rhs_v_cor_mode = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';
else
    rhs_u_cor_mode = rhs_u_adv;
    rhs_v_cor_mode = rhs_v_adv;
end
coriolis = false;

if state0.bottom
    bottom = true;
    rhs_u_fric_mode = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
    rhs_v_fric_mode = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';
else
    rhs_u_fric_mode = rhs_u_adv;
    rhs_v_fric_mode = rhs_v_adv;
end
bottom = false;

if state0.wind
    wind = true;
    rhs_u_wind_mode = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
    rhs_v_wind_mode = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';
else
    rhs_u_wind_mode = rhs_u_adv;
    rhs_v_wind_mode = rhs_v_adv;
end
wind = false;

Nu = state0.Nu;
pressure = state0.pressure;
coriolis = state0.coriolis;
bottom = state0.bottom;
wind = state0.wind;

terms.rhs_u_adv = rhs_u_adv;
terms.rhs_v_adv = rhs_v_adv;
terms.rhs_u_pg = rhs_u_pg_mode - rhs_u_adv;
terms.rhs_v_pg = rhs_v_pg_mode - rhs_v_adv;
terms.rhs_u_visc = rhs_u_visc_mode - rhs_u_adv;
terms.rhs_v_visc = rhs_v_visc_mode - rhs_v_adv;
terms.rhs_u_cor = rhs_u_cor_mode - rhs_u_adv;
terms.rhs_v_cor = rhs_v_cor_mode - rhs_v_adv;
terms.rhs_u_fric = rhs_u_fric_mode - rhs_u_adv;
terms.rhs_v_fric = rhs_v_fric_mode - rhs_v_adv;
terms.rhs_u_wind = rhs_u_wind_mode - rhs_u_adv;
terms.rhs_v_wind = rhs_v_wind_mode - rhs_v_adv;

terms.rhs_u_total = ComputeSpaceU_CS(H, H_old, eta, u, u_old, v, v_old, mask_u, dx, dy, 1.0);
terms.rhs_v_total = ComputeSpaceU_CS(H', H_old', eta', v', v_old', u', u_old', mask_v', dy, dx, -1.0)';

file_name = sprintf('terms_for_step_%06d.mat', step);
save(fullfile(output_dir, file_name), '-struct', 'terms', '-mat7-binary');
end
