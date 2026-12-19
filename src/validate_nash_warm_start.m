function results = validate_nash_warm_start(varargin)
%VALIDATE_NASH_WARM_START  Compare PF and Nash-support warm-start policies.
%
%   This script tests whether the Nash/EFM stationarity metric
%       min_w ||J(x(lambda))' w||_inf / ||w||_inf
%   can reduce warm-start effort while preserving the same direct SNB solution.
%   It compares the baseline PF ramp+bisection seed against a
%   Nash-support-guided seed on several MATPOWER cases and several budgets.
%
%   Example:
%       results = validate_nash_warm_start();
%       results = validate_nash_warm_start('Cases', {'case30','case118'});
%
%   Outputs are saved to nash_warm_start_validation.mat.

cfg = parse_args(varargin{:});
ensure_matpower(cfg.MatpowerPath);
rng(cfg.Seed, 'twister');

mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
mpopt_cpf = mpoption(mpopt, 'cpf.stop_at', 'NOSE', 'cpf.step', 0.02, ...
    'cpf.adapt_step', 1, 'cpf.step_max', 0.1);

rows = repmat(empty_row(), 0, 1);

fprintf('\n=== Nash-support warm-start validation ===\n');
fprintf('Seed: %d\n', cfg.Seed);
fprintf('%-12s %-14s %6s %10s %10s %7s %7s %9s %9s %9s\n', ...
    'case', 'mode', 'budget', 'lambda', 'errCPF', 'newton', 'PFcalls', ...
    'seedErr', 'crit', 'time');

for ic = 1:numel(cfg.Cases)
    cname = cfg.Cases{ic};
    mpcb = loadcase(cname);
    mpct = make_target_case_local(mpcb);

    lam_cpf = nan;
    if cfg.RunCpf
        try
            cpf_res = runcpf(mpcb, mpct, mpopt_cpf);
            lam_cpf = cpf_res.cpf.lam(end);
        catch ME
            warning('CPF reference failed for %s: %s', cname, ME.message);
        end
    end

    budgets = unique([cfg.PfBisectSteps(:); cfg.NashMaxBisect(:)]).';
    for ib = 1:numel(budgets)
        budget = budgets(ib);
        opts = base_direct_opts(cfg);
        opts.warm_start_mode = 'pf';
        opts.pf_bisect_steps = budget;
        opts.nash_max_bisect = budget;
        t0 = tic;
        row = run_one(cname, 'pf', budget, mpcb, mpct, mpopt, opts, lam_cpf);
        row.elapsed_external = toc(t0);
        rows(end + 1, 1) = row; %#ok<AGROW>
        print_row(row);

        opts = base_direct_opts(cfg);
        opts.warm_start_mode = 'nash_support';
        opts.pf_bisect_steps = budget;
        opts.nash_max_bisect = budget;
        opts.nash_kkt_tol = cfg.NashKktTol;
        opts.nash_bracket_tol = cfg.NashBracketTol;
        opts.nash_min_bisect = min(cfg.NashMinBisect, budget);
        opts.nash_early_stop = cfg.NashEarlyStop;
        t0 = tic;
        row = run_one(cname, 'nash_support', budget, mpcb, mpct, mpopt, opts, lam_cpf);
        row.elapsed_external = toc(t0);
        rows(end + 1, 1) = row; %#ok<AGROW>
        print_row(row);
    end
end

results = struct();
results.config = cfg;
results.rows = rows;
results.summary = summarize_rows(rows);

save(cfg.OutputFile, 'results', '-v7');
fprintf('\nSaved %s\n', cfg.OutputFile);
print_summary(results.summary);
end


function row = run_one(cname, mode, budget, mpcb, mpct, mpopt, opts, lam_cpf)
row = empty_row();
row.case_name = cname;
row.mode = mode;
row.budget = budget;
row.lambda_cpf = lam_cpf;
try
    [lam, ~, info] = direct_nose_point(mpcb, mpct, mpopt, opts);
    row.lambda = lam;
    row.converged = info.converged;
    row.newton_iter = info.n_iter;
    row.time = info.et;
    row.warm_time = info.warm_start_time;
    row.lambda_seed = info.lambda_seed;
    row.seed_abs_err = abs(lam - info.lambda_seed);
    row.err_cpf = abs(lam - lam_cpf);
    row.pf_attempts = info.warm_start.pf_attempts;
    row.pf_success = info.warm_start.pf_success;
    row.pf_fail = info.warm_start.pf_fail;
    row.ramp_count = info.warm_start.ramp_count;
    row.bisect_count = info.warm_start.bisect_count;
    row.nash_crit_seed = info.warm_start.nash_crit_seed;
    row.best_crit = info.warm_start.best_crit;
    row.support_inf_err = info.warm_start.support_inf_err;
    row.support_spread = info.warm_start.support_spread;
    row.worst_row = info.warm_start.worst_row;
    row.seed_source = info.warm_start.seed_source;
    row.status = 'ok';
catch ME
    row.status = ME.message;
end
end


function row = empty_row()
row = struct( ...
    'case_name', '', ...
    'mode', '', ...
    'budget', nan, ...
    'lambda_cpf', nan, ...
    'lambda', nan, ...
    'err_cpf', nan, ...
    'converged', false, ...
    'newton_iter', nan, ...
    'time', nan, ...
    'elapsed_external', nan, ...
    'warm_time', nan, ...
    'lambda_seed', nan, ...
    'seed_abs_err', nan, ...
    'pf_attempts', nan, ...
    'pf_success', nan, ...
    'pf_fail', nan, ...
    'ramp_count', nan, ...
    'bisect_count', nan, ...
    'nash_crit_seed', nan, ...
    'best_crit', nan, ...
    'support_inf_err', nan, ...
    'support_spread', nan, ...
    'worst_row', nan, ...
    'seed_source', '', ...
    'status', '');
end


function opts = base_direct_opts(cfg)
opts = struct();
opts.tol = cfg.Tol;
opts.max_iter = cfg.MaxIter;
opts.verbose = 0;
opts.lambda0 = cfg.Lambda0;
opts.enable_modern = false;
opts.store_iterates = false;
opts.init_perturb = 0;
end


function s = summarize_rows(rows)
ok = [rows.converged];
is_pf = strcmp({rows.mode}, 'pf') & ok;
is_nash = strcmp({rows.mode}, 'nash_support') & ok;
s = struct();
s.n_runs = numel(rows);
s.n_converged = nnz(ok);
s.pf_success_rate = mean([rows(strcmp({rows.mode}, 'pf')).converged]);
s.nash_success_rate = mean([rows(strcmp({rows.mode}, 'nash_support')).converged]);
s.mean_pf_calls_pf = mean([rows(is_pf).pf_attempts]);
s.mean_pf_calls_nash = mean([rows(is_nash).pf_attempts]);
s.mean_newton_pf = mean([rows(is_pf).newton_iter]);
s.mean_newton_nash = mean([rows(is_nash).newton_iter]);
s.mean_seed_err_pf = mean([rows(is_pf).seed_abs_err]);
s.mean_seed_err_nash = mean([rows(is_nash).seed_abs_err]);
s.mean_time_pf = mean([rows(is_pf).time]);
s.mean_time_nash = mean([rows(is_nash).time]);
s.max_err_cpf_pf = max([rows(is_pf).err_cpf]);
s.max_err_cpf_nash = max([rows(is_nash).err_cpf]);
s.mean_pf_call_reduction_pct = 100 * (s.mean_pf_calls_pf - s.mean_pf_calls_nash) / ...
    max(eps, s.mean_pf_calls_pf);
s.mean_seed_err_reduction_pct = 100 * (s.mean_seed_err_pf - s.mean_seed_err_nash) / ...
    max(eps, s.mean_seed_err_pf);
end


function print_row(row)
fprintf('%-12s %-14s %6d %10.6f %10.2e %7.0f %7.0f %9.2e %9.2e %9.3f\n', ...
    row.case_name, row.mode, row.budget, row.lambda, row.err_cpf, ...
    row.newton_iter, row.pf_attempts, row.seed_abs_err, ...
    row.nash_crit_seed, row.time);
end


function print_summary(s)
fprintf('\nSummary over converged runs:\n');
fprintf('  PF success rate:          %.1f%%\n', 100 * s.pf_success_rate);
fprintf('  Nash success rate:        %.1f%%\n', 100 * s.nash_success_rate);
fprintf('  Mean PF calls:            %.2f -> %.2f (%.1f%% reduction)\n', ...
    s.mean_pf_calls_pf, s.mean_pf_calls_nash, s.mean_pf_call_reduction_pct);
fprintf('  Mean Newton iterations:   %.2f -> %.2f\n', ...
    s.mean_newton_pf, s.mean_newton_nash);
fprintf('  Mean seed |lambda-lam0|:  %.3e -> %.3e (%.1f%% reduction)\n', ...
    s.mean_seed_err_pf, s.mean_seed_err_nash, s.mean_seed_err_reduction_pct);
fprintf('  Max CPF error:            %.3e -> %.3e\n', ...
    s.max_err_cpf_pf, s.max_err_cpf_nash);
end


function cfg = parse_args(varargin)
cfg = struct();
cfg.Cases = {'case30', 'case57', 'case118', 'case300'};
cfg.PfBisectSteps = [4 6 8 12];
cfg.NashMaxBisect = [4 6 8 12];
cfg.NashMinBisect = 2;
cfg.NashKktTol = 5e-3;
cfg.NashBracketTol = 5e-3;
cfg.NashEarlyStop = true;
cfg.Tol = 1e-8;
cfg.MaxIter = 50;
cfg.Lambda0 = 1.0;
cfg.RunCpf = true;
cfg.Seed = 20260531;
cfg.MatpowerPath = '';
cfg.OutputFile = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'data', 'nash_warm_start_validation.mat');

if mod(numel(varargin), 2) ~= 0
    error('validate_nash_warm_start: arguments must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    value = varargin{k + 1};
    if ~isfield(cfg, name)
        error('validate_nash_warm_start: unknown option %s', name);
    end
    cfg.(name) = value;
end
end


function ensure_matpower(matpower_path)
if exist('mpoption', 'file') == 2
    return;
end
if ~isempty(matpower_path)
    addpath(genpath(matpower_path));
end
if exist('mpoption', 'file') ~= 2
    error('MATPOWER is not on the MATLAB path. Pass ''MatpowerPath'', path.');
end
end


function mpct = make_target_case_local(mpcb)
define_constants;
mpct = mpcb;
mpct.bus(:, PD) = 2 * mpct.bus(:, PD);
mpct.bus(:, QD) = 2 * mpct.bus(:, QD);
mpct.gen(:, PG) = 2 * mpct.gen(:, PG);
end
