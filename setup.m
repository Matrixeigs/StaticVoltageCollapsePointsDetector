function setup()
%SETUP  Add the CPF reproduction code to the MATLAB path.
%
%   Run once per MATLAB session before calling any script in src/, e.g.
%       setup
%       gen_fig_scalability
%
%   run_all_validation.m adds src/ to the path automatically and does not
%   require this script.

root_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(root_dir, 'src'));
fprintf('Added to MATLAB path: %s\n', fullfile(root_dir, 'src'));
end
