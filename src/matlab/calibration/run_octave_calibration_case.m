function run_octave_calibration_case(varargin)
%RUN_OCTAVE_CALIBRATION_CASE CLI wrapper for headless SHEL snapshot export.
%
% Usage (Octave CLI):
%   octave-cli --quiet --eval "run_octave_calibration_case('preset.mat','out/dir','0,1,10,50,100')"

if nargin < 2
    error('Usage: run_octave_calibration_case(preset_mat_path, output_dir, [step_csv])');
end

preset_mat_path = varargin{1};
output_dir = varargin{2};

if nargin >= 3
    step_csv = varargin{3};
    step_list = parse_step_csv(step_csv);
else
    step_list = [0, 1, 10, 50, 100];
end

fprintf('Running calibration export\n');
fprintf('  preset: %s\n', preset_mat_path);
fprintf('  output: %s\n', output_dir);
fprintf('  steps : %s\n', mat2str(step_list));

export_snapshot_bundle(preset_mat_path, output_dir, step_list);

fprintf('Done. Snapshot bundle written to %s\n', output_dir);

end

function step_list = parse_step_csv(step_csv)
if isempty(step_csv)
    step_list = [0, 1, 10, 50, 100];
    return;
end

parts = strsplit(step_csv, ',');
step_list = zeros(1, numel(parts));
for i = 1:numel(parts)
    value = str2double(strtrim(parts{i}));
    if isnan(value) || value < 0 || floor(value) ~= value
        error('Invalid step value: %s', parts{i});
    end
    step_list(i) = value;
end
step_list = unique(step_list);
end
