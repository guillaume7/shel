function export_snapshot_bundle(preset_mat_path, output_dir, step_list)
%EXPORT_SNAPSHOT_BUNDLE Headless MATLAB/Octave snapshot exporter for SHEL.
%
% Usage:
%   export_snapshot_bundle('path/to/preset.mat', 'out/dir', [0 1 10 50 100])
%
% Notes:
% - Uses canonical split MATLAB implementation in src/matlab/model_handles/.
% - Loads GUI-style preset .mat variables into globals to preserve model semantics.

if nargin < 3
    step_list = [0, 1, 10, 50, 100];
end

if isempty(step_list)
    error('step_list must not be empty');
end

if ~exist(preset_mat_path, 'file')
    error('Preset file not found: %s', preset_mat_path);
end

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

step_list = unique(step_list(:)');
step_set = false(1, max(step_list) + 1);
step_set(step_list + 1) = true;

this_file_dir = fileparts(mfilename('fullpath'));
matlab_root = fileparts(this_file_dir); % src/matlab
addpath(matlab_root);
addpath(fullfile(matlab_root, 'gui'));
addpath(fullfile(matlab_root, 'model_handles'));

s = GUI_common_handles();
s.GUI_initializedglobals();

global rho0;
global rho_air;
global Nu;
global g;
global f;
global lb;
global karman;
global uwind;
global vwind;
global M;
global N;
global L;
global outputL;
global outputdt;
global dx;
global dy;
global dt;
global duration;
global gama;
global coriolis;
global bottom;
global wind;
global pressure;
global noslip;
global eta0;
global jpeg;
global myfile;
global frame;
global bmp;
global film;
global printG;
global optprint;
global CLimEta;
global CLimV;
global CLimLeft;
global CLimRight;
global tc_bump;
global tc_geostrophic;
global tc_isla;
global tc_taylor;
global bathymetryfile;
global step;
global d0;
global d0_step;
global u_closed;
global v_closed;
global flather;
global radiatelevel;
global radiatetan;
global neumann;
global bump_x0;
global bump_y0;
global bump_sx;
global bump_sy;
global bump_d0;
global isla_x0;
global isla_y0;
global isla_R;
global tracer;
global K;
global TrXo;
global TrYo;
global TrR;
global Treshold;
global npanels;
global leftprop;
global rightprop;

load(preset_mat_path);

global film;
global printG;
global optprint;
global frame;
film = false;
printG = false;
optprint = 0;
frame = 1;

global L;
global time;
global ltr;
ltr = 0;
global eta;
global u;
global v;
global H;
global H_old;
global d;
global mask;
global mask_u;
global mask_v;
global eta_old;
global u_old;
global v_old;
global curl_w;
global shearrate_w;
global strechrate_t;
global divergence_t;
global potvorticity_w;
global potvorticity_t;
global volume;
global iKe;
global iPe;
global iVort;
global iEnst;
global iSqStrain;
global iOWeiss;
global iMomentumU;
global iMomentumV;
global Tr;

ComputeModelInput();

write_snapshot_file(
    output_dir,
    0,
    time,
    eta,
    u,
    v,
    H,
    d,
    mask,
    mask_u,
    mask_v,
    curl_w,
    shearrate_w,
    strechrate_t,
    divergence_t,
    potvorticity_w,
    potvorticity_t,
    volume,
    iKe,
    iPe,
    iVort,
    iEnst,
    iSqStrain,
    iOWeiss,
    iMomentumU,
    iMomentumV,
    Tr
);

for l = 1:L
    if l <= max(step_list) && step_set(l + 1)
        write_terms_file_calibration(output_dir, l, time, H, H_old, eta, u, u_old, v, v_old, mask, mask_u, mask_v);
    end
    kernel_SHEL(l);
    if l <= max(step_list) && step_set(l + 1)
        write_snapshot_file(
            output_dir,
            l,
            time,
            eta,
            u,
            v,
            H,
            d,
            mask,
            mask_u,
            mask_v,
            curl_w,
            shearrate_w,
            strechrate_t,
            divergence_t,
            potvorticity_w,
            potvorticity_t,
            volume,
            iKe,
            iPe,
            iVort,
            iEnst,
            iSqStrain,
            iOWeiss,
            iMomentumU,
            iMomentumV,
            Tr
        );
    end
end

function write_terms_file(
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

manifest.steps = step_list;
manifest.max_step = L;
manifest.preset_mat_path = preset_mat_path;
manifest.generated_by = 'export_snapshot_bundle';
manifest.generated_at = datestr(now, 30);
save(fullfile(output_dir, 'manifest.mat'), '-struct', 'manifest', '-mat7-binary');
end

function write_snapshot_file(
    output_dir,
    step,
    model_time,
    eta,
    u,
    v,
    H,
    d,
    mask_t,
    mask_u,
    mask_v,
    curl_w,
    shearrate_w,
    strechrate_t,
    divergence_t,
    pv_w,
    pv_t,
    volume,
    iKe,
    iPe,
    iVort,
    iEnst,
    iSqStrain,
    iOWeiss,
    iMomentumU,
    iMomentumV,
    tracer
)
snap = struct();
snap.step = step;
snap.time = model_time;

if ~isempty(eta); snap.eta = eta; end
if ~isempty(u); snap.u = u; end
if ~isempty(v); snap.v = v; end
if ~isempty(H); snap.H = H; end
if ~isempty(d); snap.d = d; end

if ~isempty(mask_t); snap.mask_t = mask_t; end
if ~isempty(mask_u); snap.mask_u = mask_u; end
if ~isempty(mask_v); snap.mask_v = mask_v; end

if ~isempty(curl_w); snap.curl_w = curl_w; end
if ~isempty(shearrate_w); snap.shearrate_w = shearrate_w; end
if ~isempty(strechrate_t); snap.strechrate_t = strechrate_t; end
if ~isempty(divergence_t); snap.divergence_t = divergence_t; end

if ~isempty(pv_w); snap.pv_w = pv_w; end
if ~isempty(pv_t); snap.pv_t = pv_t; end

if step > 0 && ~isempty(volume) && numel(volume) >= step
    snap.volume = volume(step);
end
if step > 0 && ~isempty(iKe) && numel(iKe) >= step
    snap.kinetic_energy = iKe(step);
end
if step > 0 && ~isempty(iPe) && numel(iPe) >= step
    snap.potential_energy = iPe(step);
end
if step > 0 && ~isempty(iVort) && numel(iVort) >= step
    snap.integrated_vorticity = iVort(step);
end
if step > 0 && ~isempty(iEnst) && numel(iEnst) >= step
    snap.integrated_enstrophy = iEnst(step);
end
if step > 0 && ~isempty(iSqStrain) && numel(iSqStrain) >= step
    snap.integrated_sqstrain = iSqStrain(step);
end
if step > 0 && ~isempty(iOWeiss) && numel(iOWeiss) >= step
    snap.integrated_okuboweiss = iOWeiss(step);
end
if step > 0 && ~isempty(iMomentumU) && numel(iMomentumU) >= step
    snap.integrated_momentum_u = iMomentumU(step);
end
if step > 0 && ~isempty(iMomentumV) && numel(iMomentumV) >= step
    snap.integrated_momentum_v = iMomentumV(step);
end

if ~isempty(tracer)
    snap.tracer = tracer;
end

file_name = sprintf('snapshot_%06d.mat', step);
save(fullfile(output_dir, file_name), '-struct', 'snap', '-mat7-binary');
end
