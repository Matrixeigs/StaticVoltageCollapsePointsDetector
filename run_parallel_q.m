function validation=run_parallel_q(workers,cases)
%RUN_PARALLEL_Q Run independent Q-limited cases in separate MATLAB processes.
% run_parallel_q() uses four processes. Requires Parallel Computing Toolbox.
% Results go to a new parallel_results subfolder on each run.
if nargin<1 || isempty(workers),workers=4;end
opts={};
if nargin>1
    assert(iscellstr(cases) && ~isempty(cases),'Supply a cell array of MATPOWER case names.');
    opts={'OpfDmCases',cases};
end
root=fileparts(mfilename('fullpath'));
directory=fullfile(root,'parallel_results');
if ~isfolder(directory),mkdir(directory);end
[~,suffix]=fileparts(tempname(directory));
folder=fullfile('parallel_results',[char(datetime('now','Format','yyyyMMdd_HHmmss')) '_' suffix]);
fprintf('Output folder: %s\n',fullfile(root,folder));
validation=run_all_validation('OnlyOpfDm',true,'OpfDmWorkers',workers,...
    'DataDir',folder,'TableDir',folder,opts{:});
if nargin<2
    verify_q_validation(fullfile(root,folder,'opf_dm_compare.mat'));
end
end
