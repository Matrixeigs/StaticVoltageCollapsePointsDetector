%% run_extended_scalability.m
%  Extended scalability test: case18 -> case3375wp (12 cases, up to 3374 buses)
%  Saves extended_scalability.mat

cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
if exist('mpoption', 'file') ~= 2 || exist('runcpf', 'file') ~= 2
    local_mp = fullfile(cpf_root, '..', 'matpower');
    if exist(local_mp, 'dir') == 7
        addpath(genpath(local_mp));
    end
end
assert(exist('mpoption', 'file') == 2 && exist('runcpf', 'file') == 2, ...
    'MATPOWER is not on the MATLAB path. Prefer run_all_validation(''MatpowerPath'', ...).');

cases = {'case18','case30','case57','case69','case85','case118','case141', ...
         'case300','case1354pegase','case2736sp','case3012wp','case3375wp'};
n_cases = length(cases);

mpopt = mpoption('out.all',0,'verbose',0);

lam_cpf_vec   = zeros(1, n_cases);
lam_dir_vec   = zeros(1, n_cases);
err_vec       = zeros(1, n_cases);
t_cpf_vec     = zeros(1, n_cases);
t_dir_vec     = zeros(1, n_cases);
n_cpf_vec     = zeros(1, n_cases);
n_newt_vec    = zeros(1, n_cases);
n_bus_vec     = zeros(1, n_cases);
conv_vec      = false(1, n_cases);
name_vec      = cell(1, n_cases);

mpopt_cpf = mpoption('cpf.stop_at','NOSE','cpf.step',0.02, ...
                     'cpf.adapt_step',1,'cpf.step_max',0.1, ...
                     'out.all',0,'verbose',0);

for ic = 1:n_cases
    cname = cases{ic};
    fprintf('Testing %s ... ', cname);
    try
        mpcb = loadcase(cname);
        nb   = size(mpcb.bus, 1);
        n_bus_vec(ic) = nb;
        name_vec{ic}  = cname;

        mpct = mpcb;
        mpct.bus(:,3) = mpct.bus(:,3) * 2;
        mpct.bus(:,4) = mpct.bus(:,4) * 2;
        mpct.gen(:,2) = mpct.gen(:,2) * 2;

        % ---- MATPOWER CPF ----
        t0 = tic;
        res_cpf = runcpf(mpcb, mpct, mpopt_cpf);
        t_cpf   = toc(t0);
        lam_cpf = res_cpf.cpf.lam(end);
        n_steps = length(res_cpf.cpf.lam) - 1;

        % ---- Direct Nash-CPF ----
        opts.tol      = 1e-8;
        opts.max_iter = 50;   % allow more for large systems
        opts.verbose  = 0;
        opts.lambda0  = 1.0;

        t1 = tic;
        [lam_dir, ~, info] = direct_nose_point(mpcb, mpct, mpopt, opts);
        t_dir = toc(t1);

        err = abs(lam_dir - lam_cpf);

        lam_cpf_vec(ic) = lam_cpf;
        lam_dir_vec(ic) = lam_dir;
        err_vec(ic)     = err;
        t_cpf_vec(ic)   = t_cpf;
        t_dir_vec(ic)   = t_dir;
        n_cpf_vec(ic)   = n_steps;
        n_newt_vec(ic)  = info.n_iter;
        conv_vec(ic)    = info.converged;

        fprintf('lam*=%.4f, err=%.1e, CPF=%.2fs(%dsteps), Dir=%.2fs(%diter), speedup=%.1fx, conv=%d\n', ...
            lam_cpf, err, t_cpf, n_steps, t_dir, info.n_iter, t_cpf/t_dir, info.converged);
    catch e
        fprintf('FAILED: %s\n', e.message);
    end
end

% Save results
results.name       = name_vec;
results.n_bus      = n_bus_vec;
results.lam_cpf    = lam_cpf_vec;
results.lam_dir    = lam_dir_vec;
results.err        = err_vec;
results.t_cpf      = t_cpf_vec;
results.t_dir      = t_dir_vec;
results.n_cpf_steps = n_cpf_vec;
results.n_newton   = n_newt_vec;
results.converged  = conv_vec;
save(fullfile(cpf_root, 'data', 'extended_scalability.mat'), 'results');
fprintf('\nSaved: extended_scalability.mat\n');
