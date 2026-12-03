function s = model_handles
%function s = model_handles
%
%Call it this way:
% s = model_handles;
% y = s.model_compute_input(); % --> the parenthesis ARE REQUIRED!
% y = s.model_compute_output( handles );

s.model_compute_input = @ComputeModelInput;
s.model_compute_output = @ComputeModelOutput;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Here starts the model Inputs part
%%Initial conditions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

