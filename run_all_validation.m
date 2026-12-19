function validation = run_all_validation(varargin)
%RUN_ALL_VALIDATION  Rebuild all numerical validation artifacts from scratch.
%
%   validation = RUN_ALL_VALIDATION() runs the CPF reference, the direct SNB
%   solver, diagnostic SQP comparison, lambda0 sweep, robustness grid, and the
%   publication figures/tables. The script overwrites the generated .mat, .pdf,
%   and validation_tables/*.tex files, then verifies that the generated LaTeX
%   artifacts are consistent with the saved numerical results.
%
%   Optional name-value arguments:
%     'MatpowerPath'       - explicit MATPOWER root or folder containing mpoption
%     'RunLuComparison'    - true/false, default true
%     'RunFigures'         - true/false, default true
%     'RunRobustness'      - true/false, default true
%     'RunLambda0'         - true/false, default true
%     'RunFamilyComparison'- true/false, default true
%     'RunPaperReproductions' - true/false, default true
%     'OpfDmWorkers'         - local processes for independent Q cases (default 1)
%     'OnlyOpfDm'            - rebuild just the Q-limited comparison
%     'RunOpfDmComparison'    - true/false, default true
%     'OpfDmDirectGamma'      - smooth direct Q-V transition width, default 1e-3 p.u.
%     'Seed'               - deterministic RNG seed, default 20260531

cfg = parse_validation_args(varargin{:});
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
cd(root_dir);
addpath(fullfile(root_dir, 'src'));

saved_path = path;
restore_path = onCleanup(@() path(saved_path)); %#ok<NASGU>
ensure_matpower(cfg.MatpowerPath);
matpower = struct('version', mpver, 'runcpf_path', which('runcpf'));
fprintf('MATPOWER %s | CPF: %s\n', matpower.version, matpower.runcpf_path);
ensure_output_dir(cfg.TableDir);
ensure_output_dir(cfg.DataDir);
ensure_output_dir(cfg.FigDir);
addpath(fullfile(root_dir, cfg.DataDir));
rng(cfg.Seed, 'twister');

fprintf('\n=== Direct SNB-CPF validation rebuild ===\n');
fprintf('Workspace: %s\n', root_dir);
fprintf('Seed: %d\n', cfg.Seed);

validation = struct();
validation.config = cfg;
validation.matpower = matpower;

if ~cfg.OnlyOpfDm
    validation.scalability = run_scalability_validation(cfg);
    results = validation.scalability; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'extended_scalability.mat'), 'results', '-v7');
end

if cfg.RunOpfDmComparison || cfg.OnlyOpfDm
    validation.opf_dm_compare = run_opf_dm_validation(cfg);
    out = struct();
    out.avalos2009 = run_avalos2009_reference();
    out.maintex = validation.opf_dm_compare;
    save(fullfile(cfg.DataDir, 'opf_dm_compare.mat'), 'out', '-v7');
    write_q_csv(out.maintex,cfg);
    write_paper_q_table(out.maintex,cfg);
    if cfg.OnlyOpfDm
        write_opf_dm_table(out.maintex,cfg);
        disp(out.maintex.summary);
        return
    end
end



if cfg.RunLuComparison
    validation.lu_compare = run_lu_validation(cfg, validation.scalability);
    out = struct();
    out.base1 = run_base1_reference();
    out.maintex = validation.lu_compare;
    save(fullfile(cfg.DataDir, 'base1_compare.mat'), 'out', '-v7');
end

if cfg.RunLambda0
    validation.lambda0 = run_lambda0_validation(cfg, validation.scalability);
    lambda0_sweep = validation.lambda0.lambda0_sweep; %#ok<NASGU>
    results_lam0 = validation.lambda0.results; %#ok<NASGU>
    cases = validation.lambda0.cases; %#ok<NASGU>
    labels = validation.lambda0.labels; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'fig_lambda0_data.mat'), 'cases', 'labels', 'lambda0_sweep', 'results_lam0', '-v7');
end

if cfg.RunRobustness
    validation.robustness = run_robustness_validation(cfg, validation.scalability);
    case_names = validation.robustness.case_names; %#ok<NASGU>
    lambda0_list = validation.robustness.lambda0_list; %#ok<NASGU>
    perturb_list = validation.robustness.perturb_list; %#ok<NASGU>
    results = validation.robustness.results; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'direct_robustness_v2.mat'), 'case_names', 'lambda0_list', 'perturb_list', 'results', '-v7');
end

if cfg.RunFamilyComparison
    validation.family_compare = run_family_comparison_validation(cfg, validation.scalability);
    family_compare = validation.family_compare; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'method_family_comparison.mat'), 'family_compare', '-v7');
end

if cfg.RunWarmStartAblation
    validation.warm_start_ablation = run_warm_start_ablation_validation(cfg);
    results = validation.warm_start_ablation; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'nash_warm_start_validation.mat'), 'results', '-v7');
end

if cfg.RunPaperReproductions
    validation.paper_reproductions = run_paper_reproductions(cfg);
end

write_all_latex(validation, cfg);

if cfg.RunFigures
    make_theory_bridge_figure(cfg);
    make_warm_start_figure(cfg);
    make_pv_curve_figure(cfg);
    make_validation_dashboard_figure(cfg);
    make_convergence_figure(cfg);
    make_scalability_figure(cfg);
    if cfg.RunLambda0
        make_lambda0_figure(cfg);
    end
    if cfg.RunRobustness
        make_robustness_figure(cfg);
    end
end

assert_latex_consistency(validation, cfg);
assert_maintex_wiring(cfg);
save(fullfile(cfg.DataDir, 'validation_all.mat'), 'validation', '-v7');

fprintf('\nValidation rebuild complete.\n');
fprintf('Saved .mat results under %s\n', cfg.DataDir);
fprintf('Saved figures under %s\n', cfg.FigDir);
fprintf('Saved LaTeX fragments under %s\n', cfg.TableDir);
end


%% --------------------------- validation runs ---------------------------

function validation = run_scalability_validation(cfg)
cases = cfg.Cases;
n_cases = numel(cases);
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
mpopt_cpf = scalability_cpf_options(mpopt);
warm_base   = loadcase('case30');
warm_target = make_target_case(warm_base);
warm_opts   = direct_solver_opts(cfg, 1.0, 50);

for k = 1:3
    scalability_cpf_nose(warm_base, warm_target, mpopt_cpf);
    direct_nose_point(warm_base, warm_target, mpopt, warm_opts);
end



name_vec = cell(1, n_cases);
n_bus_vec = nan(1, n_cases);
lam_cpf_vec = nan(1, n_cases);
lam_dir_vec = nan(1, n_cases);
err_vec = nan(1, n_cases);
t_cpf_vec = nan(1, n_cases);
t_dir_vec = nan(1, n_cases);
t_warm_vec = nan(1, n_cases);
n_cpf_vec = nan(1, n_cases);
n_cpf_before_retry = zeros(1, n_cases);
cpf_attempts = cell(1, n_cases);
n_newt_vec = nan(1, n_cases);
final_mismatch_vec = nan(1, n_cases);
final_jtw_vec = nan(1, n_cases);
final_support_vec = nan(1, n_cases);
final_zero_vec = nan(1, n_cases);
conv_vec = false(1, n_cases);
status_vec = repmat({''}, 1, n_cases);

fprintf('\n=== Scalability/accuracy benchmark ===\n');
for ic = 1:n_cases
    cname = cases{ic};
    name_vec{ic} = cname;
    fprintf('Testing %s ... ', cname);
    try
        mpcb = loadcase(cname);
        mpct = make_target_case(mpcb);
        n_bus_vec(ic) = size(mpcb.bus, 1);

        mpopt_cpf_case = mpopt_cpf;
        if strcmpi(cname, 'case13659pegase')
            mpopt_cpf_case = mpoption(mpopt_cpf, 'cpf.step_max', 1.0);
        end
        [lam_cpf, n_steps, n_cpf_before_retry(ic), t_cpf, cpf_attempts{ic}] = ...
            scalability_cpf_nose(mpcb, mpct, mpopt_cpf_case);
        assert(isfinite(lam_cpf), 'CPF did not reach a terminal nose: %s', cpf_attempts{ic}(end).message);
     

        opts = direct_solver_opts(cfg, 1.0, 50);

     
        t1 = tic;
        [lam_dir, ~, info] = direct_nose_point(mpcb, mpct, mpopt, opts);
        t_dir = toc(t1);

        lam_cpf_vec(ic) = lam_cpf;
        lam_dir_vec(ic) = lam_dir;
        err_vec(ic) = abs(lam_dir - lam_cpf);
        t_cpf_vec(ic) = t_cpf;
        t_dir_vec(ic) = t_dir;
        t_warm_vec(ic) = info.warm_start_time;
        n_cpf_vec(ic) = n_steps;
        n_newt_vec(ic) = info.n_iter;
        final_mismatch_vec(ic) = getfield_default(info, 'final_mismatch_inf', nan);
        final_jtw_vec(ic) = getfield_default(info, 'final_JTw_inf', nan);
        final_support_vec(ic) = getfield_default(info, 'final_support_inf_err', nan);
        final_zero_vec(ic) = getfield_default(info, 'final_zero_eq_inf', nan);
        conv_vec(ic) = info.converged;
        if info.converged
            status_vec{ic} = 'ok';
            fprintf('CPF lam*=%.6f, Direct lam*=%.6f, err=%.2e, CPF=%.2fs/%d, Direct=%.2fs/%d, speedup=%.1fx\n', ...
                lam_cpf, lam_dir, err_vec(ic), t_cpf, n_steps, t_dir, info.n_iter, t_cpf / t_dir);
        else
            status_vec{ic} = sprintf('Direct did not converge after %d updates (||F||_inf=%.3e, mismatch=%.3e, JTw=%.3e).', ...
                info.n_updates, info.residual_history(end), final_mismatch_vec(ic), final_jtw_vec(ic));
            fprintf('FAILED: %s CPF lambda=%.12g, Direct lambda=%.12g\n', status_vec{ic}, lam_cpf, lam_dir);
        end
    catch ME
        status_vec{ic} = ['failed: ' ME.message];
        fprintf('FAILED: %s\n', ME.message);
    end
end

results = struct();
results.name = name_vec;
results.display_name = cellfun(@display_case_name, name_vec, 'UniformOutput', false);
results.n_bus = n_bus_vec;
results.lam_cpf = lam_cpf_vec;
results.lam_dir = lam_dir_vec;
results.err = err_vec;
results.t_cpf = t_cpf_vec;
results.t_dir = t_dir_vec;
results.t_warm_start = t_warm_vec;
results.n_cpf_steps = n_cpf_vec;
results.n_cpf_steps_before_retry = n_cpf_before_retry;
results.cpf_attempts = cpf_attempts;
results.n_newton = n_newt_vec;
results.final_mismatch_inf = final_mismatch_vec;
results.final_JTw_inf = final_jtw_vec;
results.final_support_inf_err = final_support_vec;
results.final_zero_eq_inf = final_zero_vec;
results.converged = conv_vec;
results.status = status_vec;
results.seed = cfg.Seed;
results.mpopt_cpf_step = mpopt_cpf.cpf.step;
results.mpopt_cpf_step_max = mpopt_cpf.cpf.step_max;
results.mpopt_cpf_nose_tol = mpopt_cpf.cpf.nose_tol;

validation = results;
assignin('caller', 'results', results);
assert(all(conv_vec), 'Scalability validation failed for %s.', strjoin(name_vec(~conv_vec), ', '));
[max_err, worst] = max(err_vec);
assert(max_err < cfg.MaxAbsErrTol, ...
    '%s: Direct-vs-CPF error %.3e exceeds tolerance %.3e.', name_vec{worst}, max_err, cfg.MaxAbsErrTol);
end

function mpopt_cpf = scalability_cpf_options(mpopt)
mpopt_cpf = mpoption(mpopt, ...
    'cpf.stop_at', 'NOSE', ...
    'cpf.step', 0.05, ...
    'cpf.adapt_step', 1, ...
    'cpf.step_max', 0.2, ...
    'cpf.nose_tol', 1e-8);
end

function [lam, steps, steps_before_retry, elapsed, attempts] = scalability_cpf_nose(mpcb, mpct, mpopt_cpf)
[res, elapsed, attempts, kind] = cpf_nose_with_retry(mpcb, mpct, mpopt_cpf);
lam = nan;
if strcmp(kind, 'SNB'), lam = res.cpf.lam(end); end
steps = attempts(end).steps;
steps_before_retry = sum([attempts(1:end-1).steps]);
end

function [res, elapsed, attempts, kind] = cpf_nose_with_retry(base, target, options)
% A failed corrector exits MATPOWER before adaptive step-size can act.
% First retain the selected backend, then give the legacy corrector a
% bounded retry with a higher iteration limit and tighter step sizes.
quiet_retry = mpoption(options, 'cpf.step', 0.02, 'cpf.step_max', 0.1, ...
    'pf.nr.max_it', 30);
last = mpoption(quiet_retry, 'cpf.parameterization', 2, 'cpf.step', 0.01, ...
    'cpf.step_max', 0.05, 'pf.nr.max_it', 50);
if isfield(last, 'exp') && isfield(last.exp, 'use_legacy_core')
    last = mpoption(last, 'exp.use_legacy_core', 1);
end
profiles = {options, quiet_retry, last};
attempts = repmat(struct('steps', 0, 'seconds', 0, 'message', '', 'type', '', ...
    'step', nan, 'step_max', nan, 'parameterization', nan, 'pf_nr_max_it', nan, ...
    'legacy_requested', false), 1, numel(profiles));
for k = 1:numel(profiles)
    opt = profiles{k};
    t0 = tic;
    res = runcpf(base, target, opt);
    attempts(k).seconds = toc(t0);
    attempts(k).step = opt.cpf.step;
    attempts(k).step_max = opt.cpf.step_max;
    attempts(k).parameterization = opt.cpf.parameterization;
    attempts(k).pf_nr_max_it = opt.pf.nr.max_it;
    attempts(k).legacy_requested = isfield(opt, 'exp') && ...
        isfield(opt.exp, 'use_legacy_core') && logical(opt.exp.use_legacy_core);
    [kind, attempts(k).message, attempts(k).steps] = cpf_terminal_status(res, opt);
    attempts(k).type = kind;
    if ~strcmp(kind, 'FAILED'), break; end
    if k < numel(profiles)
        next = profiles{k+1};
        fprintf('[CPF attempt %d stopped after %d steps: %s Retry step %.3g/%.3g.] ', ...
            k, attempts(k).steps, attempts(k).message, next.cpf.step, next.cpf.step_max);
    end
end
attempts = attempts(1:k);
elapsed = sum([attempts.seconds]);
end

function [kind, message, steps] = cpf_terminal_status(res, options)
kind = 'FAILED';
message = 'CPF returned without a terminal event.';
steps = 0;
if ~isfield(res, 'cpf'), return; end
cpf = res.cpf;
if isfield(cpf, 'done_msg'), message = char(cpf.done_msg); end
if ~isfield(cpf, 'lam') || isempty(cpf.lam) || ~isfinite(cpf.lam(end)), return; end
steps = numel(cpf.lam) - 1;
if ~res.success, return; end
msg = lower(message);
if options.cpf.enforce_q_lims && contains(msg, 'limit induced bifurcation')
    kind = 'LIB';
elseif options.cpf.enforce_q_lims && contains(msg, 'no ref or pv')
    kind = 'CONTROL_EXHAUSTED';
elseif isfield(cpf, 'events') && ~isempty(cpf.events) && ...
        any(strcmp({cpf.events.name}, 'NOSE') & [cpf.events.k] == steps)
    kind = 'SNB';
end
end

function out = run_lu_validation(cfg, scal)
case_list = cfg.LuCases;
n_cases = numel(case_list);
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
mpopt_cpf = scalability_cpf_options(mpopt);

rows = repmat(struct( ...
    'cpf_ref_changed', false, 'model_note', '', ...
    'case_name', '', 'display_name', '', 'n_bus', nan, ...
    'lambda_cpf', nan, 'lambda_lu', nan, 'lambda_direct', nan, ...
    'err_lu', nan, 'err_direct', nan, ...
    'time_cpf', nan, 'time_lu', nan, 'time_direct', nan, ...
    'iter_lu', nan, 'iter_direct', nan, ...
    'lu_converged', false, 'direct_converged', false, ...
    'speedup_direct_vs_cpf', nan, 'speedup_direct_vs_lu', nan, ...
    'status', 'ok'), n_cases, 1);

fprintf('\n=== Diagnostic SQP ray maximization benchmark ===\n');
for k = 1:n_cases
    cname = case_list{k};
    rows(k).case_name = cname;
    rows(k).display_name = display_case_name(cname);
    fprintf('Testing %s ... ', cname);
    try
        mpcb = loadcase(cname);
        mpct = make_target_case(mpcb);
        rows(k).n_bus = size(mpcb.bus, 1);

        % Use the scalability run as the canonical CPF/direct reference.
        idx = find(strcmp(scal.name, cname), 1);
        if isempty(idx) || ~scal.converged(idx)

            [rows(k).lambda_cpf, ~, ~, rows(k).time_cpf, attempts] = ...
                scalability_cpf_nose(mpcb, mpct, mpopt_cpf);
            assert(isfinite(rows(k).lambda_cpf), ...
                'CPF did not reach a terminal nose: %s', attempts(end).message);
            opts = direct_solver_opts(cfg, 1.0, 50);
            t2 = tic;
            [lam_direct, ~, info_direct] = direct_nose_point(mpcb, mpct, mpopt, opts);
            rows(k).time_direct = toc(t2);
            rows(k).lambda_direct = lam_direct;
            rows(k).iter_direct = info_direct.n_iter;
            rows(k).direct_converged = info_direct.converged;
        else
            rows(k).time_cpf = scal.t_cpf(idx);
            rows(k).lambda_cpf = scal.lam_cpf(idx);
            rows(k).time_direct = scal.t_dir(idx);
            rows(k).lambda_direct = scal.lam_dir(idx);
            rows(k).iter_direct = scal.n_newton(idx);
            rows(k).direct_converged = scal.converged(idx);
        end

        t1 = tic;
        [lam_lu, info_lu] = solve_lu_ray_strict(mpcb, mpct, mpopt);
        rows(k).time_lu = toc(t1);
        rows(k).lambda_lu = lam_lu;
        rows(k).iter_lu = info_lu.iterations;
        rows(k).lu_converged = info_lu.converged;

        rows(k).err_lu = abs(rows(k).lambda_lu - rows(k).lambda_cpf);
        rows(k).err_direct = abs(rows(k).lambda_direct - rows(k).lambda_cpf);
        rows(k).speedup_direct_vs_cpf = rows(k).time_cpf / rows(k).time_direct;
        rows(k).speedup_direct_vs_lu = rows(k).time_lu / rows(k).time_direct;

        fprintf('Lu=%.4f, Direct=%.4f, CPF=%.4f, errD=%.2e\n', ...
            rows(k).lambda_lu, rows(k).lambda_direct, rows(k).lambda_cpf, rows(k).err_direct);
    catch ME
        rows(k).status = ['failed: ' ME.message];
        fprintf('FAILED: %s\n', ME.message);
    end

    checkpoint.rows = rows; %#ok<NASGU>
    checkpoint.case_list = case_list; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'base1_compare_checkpoint.mat'), 'checkpoint', '-v7');
end

valid = strcmp({rows.status}, 'ok');
assert(all(valid), 'Some Lu/direct comparison rows failed.');
out.rows = rows;
out.case_list = case_list;
out.summary = summarize_lu_rows(rows(valid));
end

function out = run_lambda0_validation(cfg, scal)
cases = cfg.Lambda0Cases;
labels = cellfun(@display_case_name, cases, 'UniformOutput', false);
lambda0_sweep = cfg.Lambda0Sweep;
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);

results_lam0 = repmat(struct('case_name', '', 'label', '', 'lambda_ref', nan, ...
    'lambda0', [], 'lambda_dir', [], 'n_iter', [], 'converged', [], ...
    'rel_err_pct', []), 1, numel(cases));

fprintf('\n=== Lambda0 sensitivity sweep ===\n');
for ic = 1:numel(cases)
    cname = cases{ic};
    idx = find(strcmp(scal.name, cname), 1);
    assert(~isempty(idx), 'Missing CPF reference for %s.', cname);
    lam_ref = scal.lam_cpf(idx);
    mpcb = loadcase(cname);
    mpct = make_target_case(mpcb);
    nL = numel(lambda0_sweep);

    lam_dir = nan(1, nL);
    n_iter = nan(1, nL);
    ok = false(1, nL);
    rel_err_pct = nan(1, nL);

    for il = 1:nL
        opts = direct_solver_opts(cfg, lambda0_sweep(il), 30);
        opts.init_perturb = 0;
        [lam, ~, info] = direct_nose_point(mpcb, mpct, mpopt, opts);
        lam_dir(il) = lam;
        n_iter(il) = info.n_iter;
        ok(il) = info.converged;
        rel_err_pct(il) = abs(lam - lam_ref) / abs(lam_ref) * 100;
    end

    results_lam0(ic).case_name = cname;
    results_lam0(ic).label = labels{ic};
    results_lam0(ic).lambda_ref = lam_ref;
    results_lam0(ic).lambda0 = lambda0_sweep;
    results_lam0(ic).lambda_dir = lam_dir;
    results_lam0(ic).n_iter = n_iter;
    results_lam0(ic).converged = ok;
    results_lam0(ic).rel_err_pct = rel_err_pct;
    fprintf('%s: max rel err = %.3e%%, max iter = %d\n', ...
        labels{ic}, max(rel_err_pct), max(n_iter));
end

out.cases = cases;
out.labels = labels;
out.lambda0_sweep = lambda0_sweep;
out.results = results_lam0;
end

function out = run_robustness_validation(cfg, scal)
case_names = cfg.RobustnessCases;
lambda0_list = cfg.RobustnessLambda0;
perturb_list = cfg.RobustnessPerturb;
nC = numel(case_names);
nL = numel(lambda0_list);
nP = numel(perturb_list);
nR = nC * nL * nP;
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);

results = struct();
results.case_name = cell(nR, 1);
results.display_name = cell(nR, 1);
results.n_bus = nan(nR, 1);
results.lambda0 = nan(nR, 1);
results.perturb = nan(nR, 1);
results.rng_seed = nan(nR, 1);
results.lambda_cpf = nan(nR, 1);
results.lambda_dir = nan(nR, 1);
results.abs_err = nan(nR, 1);
results.rel_err = nan(nR, 1);
results.time_dir = nan(nR, 1);
results.n_newton = nan(nR, 1);
results.converged = false(nR, 1);

fprintf('\n=== Robustness grid ===\n');
rr = 0;
for ic = 1:nC
    cname = case_names{ic};
    idx = find(strcmp(scal.name, cname), 1);
    assert(~isempty(idx), 'Missing CPF reference for %s.', cname);
    lam_ref = scal.lam_cpf(idx);
    mpcb = loadcase(cname);
    mpct = make_target_case(mpcb);
    nb = size(mpcb.bus, 1);

    for il = 1:nL
        for ip = 1:nP
            rr = rr + 1;
            seed = cfg.Seed + 10000 * ic + 100 * il + ip;
            opts = direct_solver_opts(cfg, lambda0_list(il), 40);
            opts.init_perturb = perturb_list(ip);
            opts.rng_seed = seed;
            t0 = tic;
            [lam, ~, info] = direct_nose_point(mpcb, mpct, mpopt, opts);
            elapsed = toc(t0);

            results.case_name{rr} = cname;
            results.display_name{rr} = display_case_name(cname);
            results.n_bus(rr) = nb;
            results.lambda0(rr) = lambda0_list(il);
            results.perturb(rr) = perturb_list(ip);
            results.rng_seed(rr) = seed;
            results.lambda_cpf(rr) = lam_ref;
            results.lambda_dir(rr) = lam;
            results.abs_err(rr) = abs(lam - lam_ref);
            results.rel_err(rr) = abs(lam - lam_ref) / abs(lam_ref);
            results.time_dir(rr) = elapsed;
            results.n_newton(rr) = info.n_iter;
            results.converged(rr) = info.converged;
        end
    end

    mask = strcmp(results.case_name, cname);
    fprintf('%s: success %.1f%%, avg Newton %.2f, max rel err %.3e%%\n', ...
        display_case_name(cname), mean(results.converged(mask)) * 100, ...
        mean(results.n_newton(mask)), max(results.rel_err(mask)) * 100);
end

out.case_names = case_names;
out.lambda0_list = lambda0_list;
out.perturb_list = perturb_list;
out.results = results;
out.summary = summarize_robustness(out);
end

function out = run_family_comparison_validation(cfg, scal)
case_names = cfg.FamilyCases;
n_cases = numel(case_names);
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);

rows = repmat(struct( ...
    'case_name', '', 'display_name', '', 'n_bus', nan, ...
    'lambda_cpf', nan, 'lambda_direct', nan, ...
    'lambda_opt_proxy', nan, 'lambda_rf', nan, ...
    'err_direct_pct', nan, 'err_opt_pct', nan, 'err_rf_pct', nan, ...
    'time_direct', nan, 'time_opt_proxy', nan, 'time_rf_train', nan, ...
    'time_rf_predict', nan, 'n_train', nan, 'n_test', nan, ...
    'direct_converged', false, 'rf_model', ''), n_cases, 1);

fprintf('\n=== Method-family comparison: Direct / optimization proxy / data-driven proxy ===\n');
for ic = 1:n_cases
    cname = case_names{ic};
    rows(ic).case_name = cname;
    rows(ic).display_name = display_case_name(cname);
    fprintf('Testing %s ... ', cname);

    idx = find(strcmp(scal.name, cname), 1);
    assert(~isempty(idx), 'Missing scalability reference for %s.', cname);

    mpcb = loadcase(cname);
    mpct = make_target_case(mpcb);
    rows(ic).n_bus = size(mpcb.bus, 1);
    rows(ic).lambda_cpf = scal.lam_cpf(idx);
    rows(ic).lambda_direct = scal.lam_dir(idx);
    rows(ic).time_direct = scal.t_dir(idx);
    rows(ic).direct_converged = scal.converged(idx);
    rows(ic).err_direct_pct = abs(rows(ic).lambda_direct - rows(ic).lambda_cpf) / ...
        max(abs(rows(ic).lambda_cpf), eps) * 100;

    t_opt = tic;
    opt_proxy = solve_jacobian_margin_proxy(mpcb, mpct, mpopt, rows(ic).lambda_cpf);
    rows(ic).time_opt_proxy = toc(t_opt);
    rows(ic).lambda_opt_proxy = opt_proxy.lambda_est;
    rows(ic).err_opt_pct = abs(rows(ic).lambda_opt_proxy - rows(ic).lambda_cpf) / ...
        max(abs(rows(ic).lambda_cpf), eps) * 100;

    seed = cfg.Seed + 50000 + ic;
    t_rf = tic;
    rf_proxy = solve_data_driven_margin_proxy(mpcb, mpct, mpopt, rows(ic).lambda_cpf, ...
        cfg.FamilyTrainSamples, cfg.FamilyTestSamples, cfg.FamilyRfTrees, seed);
    rows(ic).time_rf_train = toc(t_rf);
    rows(ic).lambda_rf = rf_proxy.lambda_mean;
    rows(ic).err_rf_pct = abs(rows(ic).lambda_rf - rows(ic).lambda_cpf) / ...
        max(abs(rows(ic).lambda_cpf), eps) * 100;
    rows(ic).time_rf_predict = rf_proxy.mean_predict_time;
    rows(ic).n_train = rf_proxy.n_train;
    rows(ic).n_test = rf_proxy.n_test;
    rows(ic).rf_model = rf_proxy.model_name;

    fprintf('Direct err=%.2e%%, Opt-proxy err=%.2e%%, RF err=%.2e%%\n', ...
        rows(ic).err_direct_pct, rows(ic).err_opt_pct, rows(ic).err_rf_pct);
end

out.rows = rows;
out.case_names = case_names;
out.summary = summarize_family_rows(rows);
out.note = ['Optimization proxy reproduces the Jacobian-margin idea of VSC-OPF ', ...
    'without solving the full SDP/PV-PQ switching OPF; data-driven proxy trains ', ...
    'a fixed-seed ensemble regressor on CPF labels generated in this workspace.'];
end

function out = run_warm_start_ablation_validation(cfg)
out = validate_nash_warm_start( ...
    'Cases', cfg.WarmStartCases, ...
    'PfBisectSteps', cfg.WarmStartBudgets, ...
    'NashMaxBisect', cfg.WarmStartBudgets, ...
    'NashKktTol', cfg.NashKktTol, ...
    'NashBracketTol', cfg.NashBracketTol, ...
    'NashMinBisect', cfg.NashMinBisect, ...
    'NashEarlyStop', cfg.NashEarlyStop, ...
    'Seed', cfg.Seed, ...
    'MatpowerPath', cfg.MatpowerPath, ...
    'OutputFile', fullfile(cfg.DataDir, 'nash_warm_start_validation.mat'));
end

function out = run_paper_reproductions(cfg)
fprintf('\n=== Reproduction benchmarks from reviewed papers ===\n');
out = struct();
out.song2024 = reproduce_song2024_vsc_opf( ...
    'MatpowerPath', cfg.MatpowerPath, ...
    'Seed', cfg.Seed, ...
    'RunFmincon', cfg.SongRunFmincon, ...
    'MaxIterations', cfg.SongMaxIterations, ...
    'MaxFunctionEvaluations', cfg.SongMaxFunctionEvaluations, ...
    'TableDir', cfg.TableDir);
out.su2021 = reproduce_su2021_bt_elm( ...
    'MatpowerPath', cfg.MatpowerPath, ...
    'Seed', cfg.Seed, ...
    'NumSamples', cfg.SuNumSamples, ...
    'HiddenNeurons', cfg.SuHiddenNeurons, ...
    'OnlineUpdates', cfg.SuOnlineUpdates, ...
    'TableDir', cfg.TableDir);
end


%% ----------------------------- figures ---------------------------------

function make_theory_bridge_figure(cfg)
run(fullfile('src', 'gen_fig_theory_bridge.m'));
move_generated_fig('fig_theory_bridge.pdf', cfg.FigDir);
end

function make_warm_start_figure(cfg)
run(fullfile('src', 'gen_fig_warm_start.m'));
move_generated_fig('fig_warm_start.pdf', cfg.FigDir);
end

function make_validation_dashboard_figure(cfg)
run(fullfile('src', 'gen_fig_validation_dashboard.m'));
move_generated_fig('fig_validation_dashboard.pdf', cfg.FigDir);
end

function make_pv_curve_figure(cfg)
mpopt_cpf = mpoption('cpf.stop_at', 'NOSE', 'cpf.step', 0.015, ...
    'cpf.adapt_step', 1, 'cpf.step_max', 0.06, 'out.all', 0, ...
    'verbose', 0, 'pf.enforce_q_lims', 0);
mpopt_pf = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
mpcb = loadcase('case30');
mpct = make_target_case(mpcb);
res_cpf = runcpf(mpcb, mpct, mpopt_cpf);
lam_cpf = res_cpf.cpf.lam;
V_cpf = res_cpf.cpf.V;
[~, wb] = min(abs(V_cpf(:, end)));
Vm_pv = abs(V_cpf(wb, :));
opts = direct_solver_opts(cfg, 1.0, 30);
opts.store_iterates = true;
[lam_star, V_star, info] = direct_nose_point(mpcb, mpct, mpopt_pf, opts);
lam_it = info.lam_iterates;
Vm_it = info.Vm_iterates(wb, :);

LW = 1.8; LWt = 1.0; MS = 7; FS = 10; FN = 'Times New Roman';
C_cpf = [0 0.35 0.70]; C_dir = [0.80 0.15 0.10]; C_newt = [0.13 0.55 0.13];
fig = figure('Units', 'centimeters', 'Position', [2 2 13 9.5], 'Color', 'white');
ax = axes(fig);
plot(ax, lam_cpf, Vm_pv, '-', 'Color', C_cpf, 'LineWidth', LW, ...
    'DisplayName', 'P-V curve (MATPOWER CPF)');
hold(ax, 'on');
plot(ax, lam_it, Vm_it, '--', 'Color', C_newt, 'LineWidth', LWt, 'HandleVisibility', 'off');
plot(ax, lam_it, Vm_it, 'o', 'Color', C_newt, 'MarkerFaceColor', C_newt, ...
    'MarkerSize', MS, 'LineWidth', 0.5, ...
    'DisplayName', sprintf('Newton iterates (%d steps)', numel(lam_it)));
for i = 1:numel(lam_it)
    text(ax, lam_it(i) + 0.06, Vm_it(i) + 0.004, sprintf('$k\\!=\\!%d$', i), ...
        'Interpreter', 'latex', 'FontSize', 7.5, 'Color', 'black', 'FontName', FN);
end
Vm_star = abs(V_star(wb));
plot(ax, lam_star, Vm_star, 'p', 'Color', C_dir, 'MarkerFaceColor', C_dir, ...
    'MarkerSize', 14, 'LineWidth', 0.5, ...
    'DisplayName', sprintf('Direct $\\lambda^*=%.4f$', lam_star));
plot(ax, lam_cpf(end), Vm_pv(end), 'd', 'Color', C_cpf, 'MarkerFaceColor', 'none', ...
    'MarkerSize', 10, 'LineWidth', 1.5, ...
    'DisplayName', sprintf('CPF nose $\\lambda^*=%.4f$', lam_cpf(end)));
xlabel(ax, 'Loading parameter $\lambda$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax, sprintf('$|V_{%d}|$ (p.u.)', wb), 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax, 'P-V Curve and Direct SNB Point (IEEE 30-Bus System)', ...
    'FontName', FN, 'FontSize', FS, 'FontWeight', 'bold', 'Color', 'black');
leg = legend(ax, 'show', 'Location', 'southwest', 'Interpreter', 'latex', ...
    'FontSize', 8.5, 'FontName', FN, 'Box', 'on');
set_transparent_legend(leg);
grid(ax, 'on'); academic_style(ax);
ax2 = axes(fig, 'Position', [0.57 0.54 0.32 0.31]);
plot(ax2, lam_cpf, Vm_pv, '-', 'Color', C_cpf, 'LineWidth', LW); hold(ax2, 'on');
plot(ax2, lam_it, Vm_it, '--o', 'Color', C_newt, 'MarkerFaceColor', C_newt, ...
    'MarkerSize', 5, 'LineWidth', LWt);
plot(ax2, lam_star, Vm_star, 'p', 'Color', C_dir, 'MarkerFaceColor', C_dir, 'MarkerSize', 11);
plot(ax2, lam_cpf(end), Vm_pv(end), 'd', 'Color', C_cpf, 'MarkerFaceColor', 'none', ...
    'MarkerSize', 8, 'LineWidth', 1.5);
xlim(ax2, [lam_star - 0.4, lam_star + 0.15]);
ylim(ax2, [Vm_star - 0.08, Vm_star + 0.06]);
xlabel(ax2, '$\lambda$', 'Interpreter', 'latex', 'FontSize', 7.5, 'Color', 'black');
ylabel(ax2, '$|V|$ (p.u.)', 'Interpreter', 'latex', 'FontSize', 7.5, 'Color', 'black');
title(ax2, 'Nose-point region', 'FontSize', 7.5, 'FontName', FN, 'Color', 'black');
grid(ax2, 'on'); academic_style(ax2);
axes(ax); %#ok<LAXES>
rectangle(ax, 'Position', [lam_star - 0.4, Vm_star - 0.08, 0.55, 0.14], ...
    'EdgeColor', [0.4 0.4 0.4], 'LineStyle', '--', 'LineWidth', 0.8);
exportgraphics(fig, fullfile('figures', 'fig_pv_curve.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Saved: fig_pv_curve.pdf (bus %d, diff=%.2e)\n', wb, abs(lam_star - lam_cpf(end)));
end

function make_convergence_figure(cfg)
run(fullfile('src', 'gen_fig_convergence.m'));
move_generated_fig('fig_convergence.pdf', cfg.FigDir);
end

function move_generated_fig(fname, fig_dir)
if exist(fullfile('src', fname), 'file') == 2
    movefile(fullfile('src', fname), fullfile(fig_dir, fname));
elseif exist(fname, 'file') == 2
    movefile(fname, fullfile(fig_dir, fname));
end
end

function make_scalability_figure(~)
load(fullfile('data', 'extended_scalability.mat'), 'results');
nb = results.n_bus; t_cpf = results.t_cpf; t_dir = results.t_dir; t_warm = results.t_warm_start;
nc = results.n_cpf_steps; nn = results.n_newton; sp = t_cpf ./ t_dir;
ok = results.converged == 1;
nb = nb(ok); t_cpf = t_cpf(ok); t_dir = t_dir(ok);
nc = nc(ok); nn = nn(ok); sp = sp(ok); t_warm = t_warm(ok);
xlabels = arrayfun(@(n) sprintf('n=%d', n), nb, 'UniformOutput', false);
LW = 1.8; MS = 7; FS = 10; FN = 'Times New Roman';
C_cpf = [0 0.35 0.70]; C_dir = [0.80 0.15 0.10];
fig = figure('Units', 'centimeters', 'Position', [2 2 17 8], 'Color', 'white');
ax1 = subplot(1, 2, 1);
loglog(ax1, nb, t_cpf, 'o-', 'Color', C_cpf, 'LineWidth', LW, ...
    'MarkerSize', MS, 'MarkerFaceColor', C_cpf, 'DisplayName', 'MATPOWER CPF');
hold(ax1, 'on');
loglog(ax1, nb, t_dir, 's-', 'Color', C_dir, 'LineWidth', LW, ...
    'MarkerSize', MS, 'MarkerFaceColor', C_dir, ...
    'DisplayName', 'Direct SNB-CPF (incl. warm start)');
pC = polyfit(log(nb), log(t_cpf), 1);
pD = polyfit(log(nb), log(t_dir), 1);
nf = linspace(min(nb) * 0.85, max(nb) * 1.25, 200);
loglog(ax1, nf, exp(polyval(pC, log(nf))), '--', 'Color', C_cpf, ...
    'LineWidth', 0.8, 'HandleVisibility', 'off');
loglog(ax1, nf, exp(polyval(pD, log(nf))), '--', 'Color', C_dir, ...
    'LineWidth', 0.8, 'HandleVisibility', 'off');
xlim(ax1, [12, 1.1e5]);
ymin = min([t_cpf(:); t_dir(:)]) * 0.35;
ymax = max(t_cpf(:)) * 22.0;
ylim(ax1, [ymin, ymax]);
text(ax1, nb(end) * 1.45, exp(polyval(pC, log(nb(end) * 1.45))) * 0.65, ...
    sprintf('$t\\propto n^{%.1f}$', pC(1)), ...
    'Interpreter', 'latex', 'FontSize', 8, 'Color', 'black', 'FontName', FN);
text(ax1, nb(end) * 1.45, exp(polyval(pD, log(nb(end) * 1.45))) * 0.55, ...
    sprintf('$t\\propto n^{%.1f}$', pD(1)), ...
    'Interpreter', 'latex', 'FontSize', 8, 'Color', 'black', 'FontName', FN);
lbl_idx = [1 2 6 8 9 10 12 13 14 15];
for k = 1:numel(lbl_idx)
    i = lbl_idx(k);
    ymult = 1.75;
    if i == 10 || i == 13
        ymult = 2.05;
    elseif i == 12
        ymult = 2.10;
    elseif i == 14
        ymult = 1.85;
    elseif i == 15
        ymult = 1.85;
    end
    ylbl = min(t_cpf(i) * ymult, ymax / 3.2);
    text(ax1, nb(i), ylbl, sprintf('%.0f$\\times$', sp(i)), ...
        'Interpreter', 'latex', 'FontSize', 6.8, 'Color', 'black', ...
        'HorizontalAlignment', 'center', 'FontName', FN);
end
ws_idx = [1 2 6 8 9 10 13 15];
for k = 1:numel(ws_idx)
    i = ws_idx(k);
    yws = max(t_dir(i) * 0.48, ymin * 1.35);
    text(ax1, nb(i), yws, sprintf('ws %.2fs', t_warm(i)), ...
        'FontSize', 5.6, 'Color', C_dir, 'HorizontalAlignment', 'center', 'FontName', FN);
end
xlabel(ax1, 'Number of buses $n$', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax1, 'Solve time (s)', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax1, '(a)~Solve time vs.~system size', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'FontWeight', 'bold', 'Color', 'black');
leg1 = legend(ax1, 'show', 'Location', 'northwest', 'Interpreter', 'latex', ...
    'FontSize', 8.5, 'FontName', FN, 'Box', 'on');
set_transparent_legend(leg1);
grid(ax1, 'on'); academic_style(ax1);

ax2 = subplot(1, 2, 2);
ncase = numel(nb);
bdata = [nc(:), nn(:)];
b = bar(ax2, 1:ncase, bdata, 0.72, 'grouped');
b(1).FaceColor = C_cpf; b(1).EdgeColor = 'none';
b(2).FaceColor = C_dir; b(2).EdgeColor = 'none';
set(ax2, 'XTick', 1:ncase, 'XTickLabel', xlabels, 'XTickLabelRotation', 40, ...
    'YScale', 'log', 'FontSize', 8);
for i = 1:ncase
    text(ax2, i + b(2).XOffset, nn(i) * 2.2, num2str(nn(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', 7.5, 'Color', 'black', 'FontName', FN);
end
xlabel(ax2, 'System', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax2, 'Number of iterations (log scale)', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax2, '(b)~Iterations vs.~system size', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'FontWeight', 'bold', 'Color', 'black');
leg2 = legend(ax2, {'CPF predictor-corrector', 'Newton iterations'}, ...
    'Location', 'northwest', 'FontSize', 8.5, 'FontName', FN, 'Box', 'on');
set_transparent_legend(leg2);
grid(ax2, 'on'); ylim(ax2, [0.5, max(nc) * 8]); academic_style(ax2);
exportgraphics(fig, fullfile('figures', 'fig_scalability.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Saved: fig_scalability.pdf (%d cases, up to %d buses)\n', ncase, max(nb));
end

function make_lambda0_figure(~)
load(fullfile('data', 'fig_lambda0_data.mat'), 'lambda0_sweep', 'results_lam0', 'labels');
C = [0 0.35 0.70; 0.80 0.15 0.10];
LW = 1.8; MS = 7; FS = 10; FN = 'Times New Roman';
fig = figure('Units', 'centimeters', 'Position', [2 2 16 7.5], 'Color', 'white');
set(fig, 'Toolbar', 'none');
ax1 = subplot(1, 2, 1); ax1.Toolbar.Visible = 'off'; hold(ax1, 'on');
fill(ax1, [0.1 3.0 3.0 0.1], [0 0 35 35], [0.92 0.97 0.92], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
for ic = 1:numel(results_lam0)
    d = results_lam0(ic);
    idx = d.converged;
    plot(ax1, lambda0_sweep(idx), d.n_iter(idx), 'o-', ...
        'Color', C(ic, :), 'LineWidth', LW, 'MarkerSize', MS, ...
        'MarkerFaceColor', C(ic, :), 'DisplayName', labels{ic});
    if any(~idx)
        plot(ax1, lambda0_sweep(~idx), d.n_iter(~idx), 'x', ...
            'Color', [0.7 0 0], 'MarkerSize', 11, 'LineWidth', 2, ...
            'HandleVisibility', 'off');
    end
end
yline(ax1, 30, 'k:', '$K_{\max}$', 'LineWidth', 0.9, ...
    'Interpreter', 'latex', 'FontSize', 8, ...
    'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'bottom', ...
    'HandleVisibility', 'off');
text(ax1, 1.55, 32.0, 'reported basin', 'FontSize', 8, 'Color', 'black', ...
    'HorizontalAlignment', 'center', 'FontName', FN);
xlabel(ax1, 'Initial loading parameter $\lambda_0$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax1, 'Newton iterations', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax1, '(a)~Convergence vs.~$\lambda_0$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'FontWeight', 'bold', 'Color', 'black');
leg1 = legend(ax1, 'show', 'Location', 'east', 'FontSize', 8.5, ...
    'FontName', FN, 'Box', 'on');
set_transparent_legend(leg1);
grid(ax1, 'on'); ylim(ax1, [0 35]); xlim(ax1, [0 7.2]); academic_style(ax1);

ax2 = subplot(1, 2, 2); ax2.Toolbar.Visible = 'off'; hold(ax2, 'on');
for ic = 1:numel(results_lam0)
    d = results_lam0(ic);
    semilogy(ax2, lambda0_sweep, max(d.rel_err_pct, 1e-12), 's-', ...
        'Color', C(ic, :), 'LineWidth', LW, 'MarkerSize', MS, ...
        'MarkerFaceColor', C(ic, :), 'DisplayName', labels{ic});
end
yline(ax2, 1e-6, 'k:', '$10^{-6}$\%', 'LineWidth', 0.9, ...
    'Interpreter', 'latex', 'FontSize', 8, ...
    'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom', ...
    'HandleVisibility', 'off');
xlabel(ax2, 'Initial loading parameter $\lambda_0$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax2, 'Relative error $|\Delta\lambda^*|/\lambda^*$ (\%)', ...
    'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax2, '(b)~Accuracy vs.~$\lambda_0$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'FontWeight', 'bold', 'Color', 'black');
leg2 = legend(ax2, 'show', 'Location', 'northeast', 'FontSize', 8.5, ...
    'FontName', FN, 'Box', 'on');
set_transparent_legend(leg2);
grid(ax2, 'on'); set(ax2, 'YScale', 'log'); xlim(ax2, [0 7.2]); ylim(ax2, [1e-10 1e-5]); academic_style(ax2);
exportgraphics(fig, fullfile('figures', 'fig_lambda0.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Saved: fig_lambda0.pdf\n');
end

function make_robustness_figure(~)
load(fullfile('data', 'direct_robustness_v2.mat'), 'case_names', 'lambda0_list', 'perturb_list', 'results');
nC = numel(case_names); nL = numel(lambda0_list); nP = numel(perturb_list);
Ni_all = cell(nC, 1); Ti_all = cell(nC, 1); Ci_all = cell(nC, 1);
for ic = 1:nC
    cn = case_names{ic};
    mask = strcmp(results.case_name, cn);
    Ni = zeros(nL, nP); Ti = zeros(nL, nP); Ci = false(nL, nP);
    for il = 1:nL
        for ip = 1:nP
            r = find(mask & abs(results.lambda0 - lambda0_list(il)) < 1e-9 & ...
                abs(results.perturb - perturb_list(ip)) < 1e-9);
            if ~isempty(r)
                Ni(il, ip) = results.n_newton(r(1));
                Ti(il, ip) = results.time_dir(r(1)) * 1e3;
                Ci(il, ip) = results.converged(r(1));
            end
        end
    end
    Ni_all{ic} = Ni; Ti_all{ic} = Ti; Ci_all{ic} = Ci;
end
FN = 'Times New Roman'; FS = 8.5;
pert_lbl = arrayfun(@(x) sprintf('%.1f\\%%', x * 100), perturb_list, 'UniformOutput', false);
lam0_str = arrayfun(@(x) sprintf('%.2f', x), lambda0_list, 'UniformOutput', false);
case_lbl = cellfun(@display_case_name, case_names, 'UniformOutput', false);
clim_step = [1 40]; clim_time = [0 max(cellfun(@(x) max(x(:)), Ti_all))];
cmap1 = flipud(hot(256)); cmap2 = parula(256);
fig = figure('Units', 'centimeters', 'Position', [1 1 22 11], 'Color', 'white');
set(fig, 'Toolbar', 'none');
tl = tiledlayout(fig, 2, nC, 'TileSpacing', 'tight', 'Padding', 'compact');
for ic = 1:nC
    Ni = Ni_all{ic}; Ti = Ti_all{ic}; Ci = Ci_all{ic};
    ax = nexttile(ic); ax.Toolbar.Visible = 'off';
    imagesc(ax, Ni); colormap(ax, cmap1); caxis(ax, clim_step);
    cb = colorbar(ax); cb.Label.String = 'Newton iterations';
    cb.Label.FontName = FN; cb.Label.FontSize = FS; cb.Label.Color = 'black'; cb.Color = 'black';
    set(ax, 'XTick', 1:nP, 'XTickLabel', pert_lbl, 'YTick', 1:nL, ...
        'YTickLabel', lam0_str, 'FontSize', FS, 'FontName', FN, ...
        'TickDir', 'in', 'XColor', 'black', 'YColor', 'black', 'Box', 'on', 'Color', 'white');
    xlabel(ax, 'Perturbation $\delta$', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
    ylabel(ax, '$\lambda_0$', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
    title(ax, sprintf('%s -- iterations', case_lbl{ic}), ...
        'FontName', FN, 'FontSize', FS, 'FontWeight', 'bold', 'Color', 'black');
    hold(ax, 'on');
    [rr, cc] = find(~Ci);
    if ~isempty(rr)
        plot(ax, cc, rr, 'x', 'Color', [0.7 0 0], 'MarkerSize', 10, 'LineWidth', 2);
    end
    for il = 1:nL
        for ip = 1:nP
            if Ni(il, ip) > 0
                text(ax, ip, il, sprintf('%d', Ni(il, ip)), ...
                    'HorizontalAlignment', 'center', 'FontSize', 7.5, ...
                    'Color', 'black', 'FontName', FN, 'FontWeight', 'bold');
            end
        end
    end

    ax2 = nexttile(ic + nC); ax2.Toolbar.Visible = 'off';
    imagesc(ax2, Ti); colormap(ax2, cmap2); caxis(ax2, clim_time);
    cb2 = colorbar(ax2); cb2.Label.String = 'Solve time (ms)';
    cb2.Label.FontName = FN; cb2.Label.FontSize = FS; cb2.Label.Color = 'black'; cb2.Color = 'black';
    set(ax2, 'XTick', 1:nP, 'XTickLabel', pert_lbl, 'YTick', 1:nL, ...
        'YTickLabel', lam0_str, 'FontSize', FS, 'FontName', FN, ...
        'TickDir', 'in', 'XColor', 'black', 'YColor', 'black', 'Box', 'on', 'Color', 'white');
    xlabel(ax2, 'Perturbation $\delta$', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
    ylabel(ax2, '$\lambda_0$', 'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
    title(ax2, sprintf('%s -- time (ms)', case_lbl{ic}), ...
        'FontName', FN, 'FontSize', FS, 'FontWeight', 'bold', 'Color', 'black');
    hold(ax2, 'on');
    for il = 1:nL
        for ip = 1:nP
            if Ti(il, ip) > 0
                text(ax2, ip, il, sprintf('%.0f', Ti(il, ip)), ...
                    'HorizontalAlignment', 'center', 'FontSize', 7, ...
                    'Color', 'black', 'FontName', FN);
            end
        end
    end
end
title(tl, 'Robustness of Direct SNB-CPF Solver (7$\times$5 Sampling Grid)', ...
    'FontSize', 10, 'FontName', FN, 'FontWeight', 'bold', ...
    'Interpreter', 'latex', 'Color', 'black');
exportgraphics(fig, fullfile('figures', 'robustness_heatmap.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Saved: robustness_heatmap.pdf (%dx%d grid, %d cases)\n', nL, nP, nC);
end


%% ------------------------- LaTeX generation ----------------------------

function write_all_latex(validation, cfg)
summary = compute_summary(validation);
write_numbers_file(summary, cfg);
write_scalability_table(validation.scalability, summary, cfg);
if isfield(validation, 'lu_compare')
    write_lu_table(validation.lu_compare, cfg);
end
if isfield(validation, 'robustness')
    write_robustness_table(validation.robustness, cfg);
end
if isfield(validation, 'family_compare')
    write_family_comparison_table(validation.family_compare, cfg);
end
if isfield(validation, 'warm_start_ablation')
    write_warm_start_ablation_table(validation.warm_start_ablation, cfg);
end
if isfield(validation, 'opf_dm_compare')
    write_opf_dm_table(validation.opf_dm_compare, cfg);
end
write_consistency_table(validation.scalability, cfg);
end

function summary = compute_summary(validation)
scal = validation.scalability;
ok = scal.converged == 1;
speed = scal.t_cpf ./ scal.t_dir;
pC = polyfit(log(scal.n_bus(ok)), log(scal.t_cpf(ok)), 1);
pD = polyfit(log(scal.n_bus(ok)), log(scal.t_dir(ok)), 1);

summary = struct();
summary.n_cases = nnz(ok);
summary.min_bus = min(scal.n_bus(ok));
summary.max_bus = max(scal.n_bus(ok));
summary.max_abs_err = max(scal.err(ok));
summary.min_speedup = min(speed(ok));
summary.max_speedup = max(speed(ok));
summary.max_cpf_steps = max(scal.n_cpf_steps(ok));
summary.min_cpf_steps = min(scal.n_cpf_steps(ok));
summary.min_newton = min(scal.n_newton(ok));
summary.max_newton = max(scal.n_newton(ok));
summary.large_mask = scal.n_bus >= 3000 & ok;
summary.large_min_speedup = min(speed(summary.large_mask));
summary.large_max_speedup = max(speed(summary.large_mask));
summary.large_min_cpf_steps = min(scal.n_cpf_steps(summary.large_mask));
summary.large_max_cpf_steps = max(scal.n_cpf_steps(summary.large_mask));
summary.large_min_newton = min(scal.n_newton(summary.large_mask));
summary.large_max_newton = max(scal.n_newton(summary.large_mask));
summary.pow_cpf = pC(1);
summary.pow_direct = pD(1);
if isfield(scal, 't_warm_start')
    summary.mean_warm_start_time = mean(scal.t_warm_start(ok));
    summary.max_warm_start_time = max(scal.t_warm_start(ok));
    summary.mean_warm_start_frac_pct = mean(scal.t_warm_start(ok) ./ scal.t_dir(ok)) * 100;
else
    summary.mean_warm_start_time = nan;
    summary.max_warm_start_time = nan;
    summary.mean_warm_start_frac_pct = nan;
end

idx30 = find(strcmp(scal.name, 'case30'), 1);
if ~isempty(idx30)
    summary.pv_lambda = scal.lam_dir(idx30);
    summary.pv_abs_err = scal.err(idx30);
    summary.pv_newton = scal.n_newton(idx30);
else
    summary.pv_lambda = nan;
    summary.pv_abs_err = nan;
    summary.pv_newton = nan;
end

if isfield(validation, 'lu_compare')
    summary.lu = validation.lu_compare.summary;
end
if isfield(validation, 'lambda0')
    [mx_iter, mx_err_basin] = lambda0_basin_stats(validation.lambda0, [0.1 3.0]);
    summary.lambda0_basin_max_iter = mx_iter;
    summary.lambda0_basin_max_rel_err_pct = mx_err_basin;
end
if isfield(validation, 'robustness')
    summary.robustness = validation.robustness.summary;
end
if isfield(validation, 'family_compare')
    summary.family_compare = validation.family_compare.summary;
end
if isfield(validation, 'warm_start_ablation')
    summary.warm_start_ablation = validation.warm_start_ablation.summary;
end
if isfield(validation, 'paper_reproductions')
    summary.paper_reproductions = summarize_paper_reproductions(validation.paper_reproductions);
end
end

function write_numbers_file(summary, cfg)
fn = fullfile(cfg.TableDir, 'validation_numbers.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
macro(fid, 'ValNumCases', '%d', summary.n_cases);
macro(fid, 'ValMinBus', '%d', summary.min_bus);
macro(fid, 'ValMaxBus', '%d', summary.max_bus);
macro(fid, 'ValMaxAbsErr', '%s', sci_tex(summary.max_abs_err, 1));
macro(fid, 'ValMinSpeedup', '%.1f', summary.min_speedup);
macro(fid, 'ValMaxSpeedup', '%.1f', summary.max_speedup);
macro(fid, 'ValMinCpfSteps', '%d', summary.min_cpf_steps);
macro(fid, 'ValMaxCpfSteps', '%d', summary.max_cpf_steps);
macro(fid, 'ValMinNewton', '%d', summary.min_newton);
macro(fid, 'ValMaxNewton', '%d', summary.max_newton);
macro(fid, 'ValLargeMinSpeedup', '%.0f', summary.large_min_speedup);
macro(fid, 'ValLargeMaxSpeedup', '%.0f', summary.large_max_speedup);
macro(fid, 'ValLargeMinCpfSteps', '%d', summary.large_min_cpf_steps);
macro(fid, 'ValLargeMaxCpfSteps', '%d', summary.large_max_cpf_steps);
macro(fid, 'ValLargeMinNewton', '%d', summary.large_min_newton);
macro(fid, 'ValLargeMaxNewton', '%d', summary.large_max_newton);
macro(fid, 'ValCpfPower', '%.1f', summary.pow_cpf);
macro(fid, 'ValDirectPower', '%.1f', summary.pow_direct);
macro(fid, 'ValMeanWarmStartTime', '%.3f', summary.mean_warm_start_time);
macro(fid, 'ValMaxWarmStartTime', '%.3f', summary.max_warm_start_time);
macro(fid, 'ValMeanWarmStartFracPct', '%.1f', summary.mean_warm_start_frac_pct);
macro(fid, 'ValPvLambda', '%.4f', summary.pv_lambda);
macro(fid, 'ValPvAbsErr', '%s', sci_tex(summary.pv_abs_err, 1));
macro(fid, 'ValPvNewton', '%d', summary.pv_newton);
if isfield(summary, 'lu')
    macro(fid, 'ValMeanErrLu', '%s', sci_tex(summary.lu.mean_err_lu, 3));
    macro(fid, 'ValMeanErrDirect', '%s', sci_tex(summary.lu.mean_err_direct, 3));
    macro(fid, 'ValMeanSpeedupDirectLu', '%.2f', summary.lu.mean_speedup_direct_vs_lu);
    macro(fid, 'ValMeanSpeedupDirectCpf', '%.2f', summary.lu.mean_speedup_direct_vs_cpf);
end
if isfield(summary, 'lambda0_basin_max_iter')
    macro(fid, 'ValLambdaBasinMaxIter', '%d', summary.lambda0_basin_max_iter);
    macro(fid, 'ValLambdaBasinMaxRelErrPct', '%s', sci_tex(summary.lambda0_basin_max_rel_err_pct, 1));
end
if isfield(summary, 'robustness')
    rob = summary.robustness;
    macro(fid, 'ValRobRunsPerSystem', '%d', rob.runs_per_system);
    macro(fid, 'ValRobLambdaRangeFactor', '%.0f', max(rob.lambda0_list) / min(rob.lambda0_list));
    macro(fid, 'ValRobMaxPerturbPct', '%.0f', max(rob.perturb_list) * 100);
    n_small = min(2, numel(rob.success_pct));
    macro(fid, 'ValRobSmallSuccessPct', '%.1f', min(rob.success_pct(1:n_small)));
    macro(fid, 'ValRobLargeSuccessPct', '%.1f', rob.success_pct(end));
    macro(fid, 'ValRobLargeMaxRelErrPct', '%s', sci_tex(rob.max_rel_err_pct(end), 2));
end
if isfield(summary, 'family_compare')
    fam = summary.family_compare;
    macro(fid, 'ValFamilyCases', '%d', fam.n_cases);
    macro(fid, 'ValFamilyOptMeanErrPct', '%s', sci_tex(fam.opt_mean_rel_err_pct, 2));
    macro(fid, 'ValFamilyRfMeanErrPct', '%s', sci_tex(fam.rf_mean_rel_err_pct, 2));
    macro(fid, 'ValFamilyDirectMeanErrPct', '%s', sci_tex(fam.direct_mean_rel_err_pct, 2));
    macro(fid, 'ValFamilyOptMeanTime', '%.3f', fam.opt_mean_time);
    macro(fid, 'ValFamilyRfMeanTime', '%.3f', fam.rf_mean_pred_time);
end
if isfield(summary, 'warm_start_ablation')
    ws = summary.warm_start_ablation;
    macro(fid, 'ValWarmPfMeanNewton', '%.2f', ws.mean_newton_pf);
    macro(fid, 'ValWarmNashMeanNewton', '%.2f', ws.mean_newton_nash);
    macro(fid, 'ValWarmSeedErrReductionPct', '%.1f', ws.mean_seed_err_reduction_pct);
    macro(fid, 'ValWarmMaxCpfErr', '%s', sci_tex(max(ws.max_err_cpf_pf, ws.max_err_cpf_nash), 2));
end
if isfield(summary, 'paper_reproductions')
    pr = summary.paper_reproductions;
    macro(fid, 'ValSongSOneMargin', '%.4f', pr.song_s1_margin);
    macro(fid, 'ValSongSThreeJM', '%.4f', pr.song_s3_jm);
    macro(fid, 'ValSuNumSamples', '%d', pr.su_num_samples);
    macro(fid, 'ValSuBtElmRmse', '%.4f', pr.su_bt_rmse);
    macro(fid, 'ValSuRfRmse', '%.4f', pr.su_rf_rmse);
    macro(fid, 'ValSuPiNinetyFivePicp', '%.3f', pr.su_pi95_picp);
end
fclose(fid);
end

function write_scalability_table(results, summary, cfg)
fn = fullfile(cfg.TableDir, 'table_results.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n\\tiny\n\\setlength{\\tabcolsep}{1.6pt}\n');
fprintf(fid, '\\caption{CPF Nose-Point Agreement on %d Benchmark Systems}\n', numel(results.name));
fprintf(fid, '\\label{tab:results}\n');
fprintf(fid, '\\resizebox{0.90\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrrr}\n\\hline\n');
fprintf(fid, 'System & Buses & CPF $\\lambda^*$ & Direct $\\lambda^*$ & $|\\Delta\\lambda^*|$ \\\\\n');
fprintf(fid, '\\hline\n');
for i = 1:numel(results.name)
    fprintf(fid, '%-12s & %5d & %.4f & %.4f & $%s$ \\\\\n', ...
        results.display_name{i}, round(results.n_bus(i)), results.lam_cpf(i), ...
        results.lam_dir(i), sci_tex(results.err(i), 1));
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\end{tabular}\n}\n\\end{table}\n');
fclose(fid);
end

function write_lu_table(out, cfg)
fn = fullfile(cfg.TableDir, 'table_lu_direct_cpf.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n\\scriptsize\n\\setlength{\\tabcolsep}{2.0pt}\n');
fprintf(fid, '\\caption{Diagnostic SQP Ray Maximization vs. Direct vs. CPF on the %d Systems}\n', numel(out.rows));
fprintf(fid, '\\label{tab:lu_direct_cpf}\n');
fprintf(fid, '\\resizebox{\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrrrrrrrrrrr}\n\\hline\n');
fprintf(fid, 'System & Buses & $\\lambda_{\\mathrm{Lu}}$ & $\\lambda_{\\mathrm{Direct}}$ & $\\lambda_{\\mathrm{CPF}}$ & $t_{\\mathrm{Lu}}$ (s) & $t_{\\mathrm{Direct}}$ (s) & $t_{\\mathrm{CPF}}$ (s) & $|\\Delta\\lambda|_{\\mathrm{Lu}}$ & $|\\Delta\\lambda|_{\\mathrm{Direct}}$ & Iter. Lu & Iter. Direct \\\\\n');
fprintf(fid, '\\hline\n');
rows = out.rows;
for i = 1:numel(rows)
    fprintf(fid, '%-12s & %5d & %.4f & %.4f & %.4f & %.3f & %.3f & %.3f & $%s$ & $%s$ & %2d & %2d \\\\\n', ...
        rows(i).display_name, round(rows(i).n_bus), rows(i).lambda_lu, ...
        rows(i).lambda_direct, rows(i).lambda_cpf, rows(i).time_lu, ...
        rows(i).time_direct, rows(i).time_cpf, sci_tex(rows(i).err_lu, 2), ...
        sci_tex(rows(i).err_direct, 2), round(rows(i).iter_lu), round(rows(i).iter_direct));
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Lu-SQP warning: on PEGASE-1354/SP-2736/WP-3012/WP-3375, Lu converges to a low-$\\lambda$ local KKT point.}\\\\\n');
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Fairness setting: same loading path, same Q-limit setting, full runtime includes initialization.}\\\\\n');
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Summary (%d cases): mean $|\\Delta\\lambda|_{\\mathrm{Lu}}=%s$, mean $|\\Delta\\lambda|_{\\mathrm{Direct}}=%s$.}\\\\\n', ...
    numel(out.rows), sci_tex(out.summary.mean_err_lu, 3), sci_tex(out.summary.mean_err_direct, 3));
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Mean speedup of Direct: %.2f$\\times$ over Lu-SQP and %.2f$\\times$ over CPF.}\n', ...
    out.summary.mean_speedup_direct_vs_lu, out.summary.mean_speedup_direct_vs_cpf);
fprintf(fid, '\\end{tabular}\n}\n\\end{table}\n');
fclose(fid);
end

function write_robustness_table(out, cfg)
fn = fullfile(cfg.TableDir, 'table_robustness.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[t]\n');
fprintf(fid, '\\centering\n\\footnotesize\n\\setlength{\\tabcolsep}{4.0pt}\n');
fprintf(fid, '\\caption{Robustness Study of the Direct Solver}\n');
fprintf(fid, '\\label{tab:robustness}\n');
fprintf(fid, '\\begin{tabular}{lrrr}\n\\hline\n');
fprintf(fid, 'System & Runs & Success (\\%%) & Max final rel. error (\\%%) \\\\\n');
fprintf(fid, '\\hline\n');
s = out.summary;
for i = 1:numel(s.case_names)
    fprintf(fid, '%-8s & %2d & %.1f & $%s$ \\\\\n', ...
        display_case_name(s.case_names{i}), s.runs(i), s.success_pct(i), ...
        sci_tex(s.max_rel_err_pct(i), 2));
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\end{table}\n');
fclose(fid);
end

function write_family_comparison_table(out, cfg)
fn = fullfile(cfg.TableDir, 'table_family_comparison.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n\\footnotesize\n\\setlength{\\tabcolsep}{4.0pt}\n');
fprintf(fid, '\\caption{Comparison Across Optimization and Data-Driven Methods}\n');
fprintf(fid, '\\label{tab:family_comparison}\n');
fprintf(fid, '\\begin{tabular}{lrrr}\n\\hline\n');
fprintf(fid, 'System & Direct err. (\\%%) & Opt. err. (\\%%) & RF err. (\\%%) \\\\\n');
fprintf(fid, '\\hline\n');
rows = out.rows;
for i = 1:numel(rows)
    fprintf(fid, '%-8s & $%s$ & %.2f & %.2f \\\\\n', ...
        rows(i).display_name, sci_tex(rows(i).err_direct_pct, 2), ...
        rows(i).err_opt_pct, rows(i).err_rf_pct);
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\vspace{-1mm}\n');
fprintf(fid, '\\begin{minipage}{\\columnwidth}\n');
fprintf(fid, '\\scriptsize\n');
fprintf(fid, ['Opt.: linearized Jacobian-minimum-singular-value estimator. ', ...
    'RF: reproducible random-forest ensemble trained on CPF labels (%d train/%d test samples per system). '], ...
    rows(1).n_train, rows(1).n_test);
fprintf(fid, ['Mean error: Direct $%s\\%%$, Opt. $%s\\%%$, RF $%s\\%%$.\n'], ...
    sci_tex(out.summary.direct_mean_rel_err_pct, 2), ...
    sci_tex(out.summary.opt_mean_rel_err_pct, 2), ...
    sci_tex(out.summary.rf_mean_rel_err_pct, 2));
fprintf(fid, '\\end{minipage}\n');
fprintf(fid, '\\end{table}\n');
fclose(fid);
end

function write_warm_start_ablation_table(out, cfg)
fn = fullfile(cfg.TableDir, 'table_warm_start_ablation.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n\\footnotesize\n\\setlength{\\tabcolsep}{3.5pt}\n');
fprintf(fid, '\\caption{Warm-Start Comparison: PF-Only Versus Nash-KKT Initialization}\n');
fprintf(fid, '\\label{tab:warm_start_ablation}\n');
fprintf(fid, '\\begin{tabular}{lrrrr}\n\\hline\n');
fprintf(fid, 'Warm start & Success (\\%%) & Newton iter. & Init.\\ err. & CPF err. \\\\\n');
fprintf(fid, '\\hline\n');
rows = out.rows;
write_warm_summary_row(fid, 'PF-only', rows, 'pf');
write_warm_summary_row(fid, 'PF + $\rho_{\mathrm N}$', rows, 'nash_support');
fprintf(fid, '\\hline\n');
fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\end{table}\n');
fclose(fid);
end

function write_warm_summary_row(fid, label, rows, mode)
mask = strcmp({rows.mode}, mode);
ok = mask & [rows.converged];
fprintf(fid, '%s & %.1f & %.2f & $%s$ & $%s$ \\\\\n', ...
    label, 100 * mean([rows(mask).converged]), ...
    mean([rows(ok).newton_iter]), ...
    sci_tex(mean([rows(ok).seed_abs_err]), 2), ...
    sci_tex(max([rows(ok).err_cpf]), 2));
end

function write_consistency_table(scal, cfg)
fn = fullfile(cfg.TableDir, 'table_consistency_diagnostics.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[t]\n');
fprintf(fid, '\\centering\n\\scriptsize\n\\setlength{\\tabcolsep}{2.0pt}\n');
fprintf(fid, '\\caption{Final Nash-KKT and Row-Consistency Diagnostics}\n');
fprintf(fid, '\\label{tab:consistency_diagnostics}\n');
fprintf(fid, '\\resizebox{\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrrr}\n\\hline\n');
fprintf(fid, 'System & $\\|f\\|_\\infty$ & $\\|J^\\top\\mathbf w\\|_\\infty$ & $\\max_{\\mathcal K_+}|h_i-\\lambda^*|$ & $\\max_{\\mathcal K_0}|T_j|$ \\\\\n');
fprintf(fid, '\\hline\n');
idx = find(ismember(scal.name, {'case30', 'case118', 'case300'}));
for k = idx(:).'
    fprintf(fid, '%-8s & $%s$ & $%s$ & $%s$ & $%s$ \\\\\n', ...
        scal.display_name{k}, ...
        sci_tex(scal.final_mismatch_inf(k), 2), ...
        sci_tex(scal.final_JTw_inf(k), 2), ...
        sci_tex(scal.final_support_inf_err(k), 2), ...
        sci_tex(scal.final_zero_eq_inf(k), 2));
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\end{tabular}\n}\n');
fprintf(fid, '\\end{table}\n');
fclose(fid);
end

function assert_latex_consistency(validation, cfg)
summary = compute_summary(validation);

table_results = fileread(fullfile(cfg.TableDir, 'table_results.tex'));
scal = validation.scalability;
assert(has_text(table_results, sprintf('%.4f', scal.lam_dir(end))), ...
    'table_results.tex does not contain current direct lambda values.');

numbers = fileread(fullfile(cfg.TableDir, 'validation_numbers.tex'));
assert(has_text(numbers, sprintf('\\newcommand{\\ValMaxBus}{%d}', summary.max_bus)), ...
    'validation_numbers.tex max bus macro mismatch.');
assert(has_text(numbers, sprintf('\\newcommand{\\ValMaxSpeedup}{%.1f}', summary.max_speedup)), ...
    'validation_numbers.tex speedup macro mismatch.');

if isfield(validation, 'robustness')
    table_rob = fileread(fullfile(cfg.TableDir, 'table_robustness.tex'));
    s = validation.robustness.summary;
    assert(has_text(table_rob, sprintf('%.1f', s.success_pct(end))), ...
        'table_robustness.tex large-system success mismatch.');
end
if isfield(validation, 'family_compare')
    table_family = fileread(fullfile(cfg.TableDir, 'table_family_comparison.tex'));
    f = validation.family_compare.summary;
    assert(has_text(table_family, sci_tex(f.direct_mean_rel_err_pct, 2)), ...
        'table_family_comparison.tex direct mean error mismatch.');
    assert(has_text(table_family, sprintf('%d train/%d test', ...
        validation.family_compare.rows(1).n_train, validation.family_compare.rows(1).n_test)), ...
        'table_family_comparison.tex training/test count mismatch.');
end
if isfield(validation, 'paper_reproductions')
    assert_paper_reproduction_tables(validation.paper_reproductions, cfg);
end
fprintf('LaTeX/result consistency assertions passed.\n');
end

function assert_maintex_wiring(cfg)
main_file = fullfile('..', 'main_v3.tex');
if exist(main_file, 'file') ~= 2
    warning('main_v3.tex not found; skipping main-text wiring assertion.');
    return;
end
txt = fileread(main_file);
required = {
    '\input{validation_tables/validation_numbers.tex}'
    '\input{validation_tables/table_warm_start_ablation.tex}'
    '\input{validation_tables/table_consistency_diagnostics.tex}'
    '\input{validation_tables/table_family_comparison.tex}'
    '\input{validation_tables/table_robustness.tex}'
    };
for i = 1:numel(required)
    assert(has_text(txt, required{i}), 'main_v3.tex is not wired to %s.', required{i});
end
assert(~has_text(txt, 'IEEE-300 & 35 & 91.4'), ...
    'main_v3.tex still contains stale hard-coded robustness values.');
fprintf('main_v3.tex wiring assertions passed.\n');
end


%% ----------------------------- helpers ---------------------------------

function cfg = parse_validation_args(varargin)
cfg = struct();
cfg.MatpowerPath = '';
cfg.RunLuComparison = true;
cfg.RunFigures = true;
cfg.RunRobustness = true;
cfg.RunLambda0 = true;
cfg.RunFamilyComparison = true;
cfg.RunWarmStartAblation = true;
cfg.RunPaperReproductions = true;

cfg.RunOpfDmComparison = true;
cfg.OnlyOpfDm = false;
cfg.OpfDmWorkers = 1;
cfg.OpfDmSolver = 'mips';
cfg.OpfDmDirectGamma = 1e-3;


cfg.Seed = 20260531;
cfg.TableDir = 'validation_tables';
cfg.DataDir = 'data';
cfg.FigDir = 'figures';
cfg.MaxAbsErrTol = 5e-8;

cfg.Cases = {'case18', 'case30', 'case57', 'case69', 'case85', 'case118', ...
    'case141', 'case300', 'case1354pegase', 'case2736sp', 'case3012wp', 'case3375wp', ...
    'case6468rte', 'case8387pegase', 'case13659pegase'};
cfg.LuCases = {'case18', 'case30', 'case57', 'case69', 'case85', 'case118', ...
    'case141', 'case300', 'case1354pegase', 'case2736sp', 'case3012wp', 'case3375wp'};

cfg.OpfDmCases = {'case18', 'case30', 'case57', 'case69', 'case85', 'case118', ...
    'case141', 'case300', 'case1354pegase', 'case2736sp', 'case3012wp', 'case3375wp', ...
    'case6468rte', 'case8387pegase', 'case13659pegase'};

cfg.Lambda0Cases = {'case30', 'case118'};
cfg.Lambda0Sweep = [0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 1.0, 1.3, 1.5, ...
    1.7, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0];
cfg.RobustnessCases = {'case30', 'case118', 'case300'};
cfg.RobustnessLambda0 = [0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 4.0];
cfg.RobustnessPerturb = [0, 0.005, 0.01, 0.02, 0.03];
cfg.FamilyCases = {'case30', 'case57', 'case118', 'case300'};
cfg.WarmStartCases = {'case30', 'case57', 'case118'};
cfg.WarmStartBudgets = [4 6 8 12];
cfg.FamilyTrainSamples = 40;
cfg.FamilyTestSamples = 15;
cfg.FamilyRfTrees = 80;
cfg.DirectWarmStartMode = 'nash_support';
cfg.NashKktTol = 5e-3;
cfg.NashBracketTol = 5e-3;
cfg.NashMinBisect = 2;
cfg.NashMaxBisect = 20;
cfg.NashEarlyStop = true;
cfg.SongRunFmincon = false;
cfg.SongMaxIterations = 20;
cfg.SongMaxFunctionEvaluations = 12000;
cfg.SuNumSamples = 220;
cfg.SuHiddenNeurons = 80;
cfg.SuOnlineUpdates = 30;

if mod(numel(varargin), 2) ~= 0
    error('Arguments must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    key = varargin{k};
    val = varargin{k + 1};
    if ~isfield(cfg, key)
        error('Unknown option: %s', key);
    end
    cfg.(key) = val;
end
end

function ensure_matpower(user_path)
root = fileparts(mfilename('fullpath'));
if isempty(user_path)
    paths = {fullfile(root, '..', '..', 'matpower'), fullfile(root, '..', 'matpower'), ...
        getenv('MATPOWER_HOME'), fullfile(root, '..', 'matpower8.1'), ...
        fullfile(getenv('HOME'), 'Codes', 'matpower'), ...
        fullfile(getenv('HOME'), 'Codes', 'matpower8.1')};
else
    paths = {char(user_path)};
end
for k = 1:numel(paths)
    p = paths{k};
    if isempty(p) || exist(p, 'dir') ~= 7, continue; end
    addpath(p, '-begin');
    if exist(fullfile(p, 'install_matpower.m'), 'file') == 2
        if install_matpower(1, 0, 0, 1), return; end
    elseif exist(fullfile(p, 'mpoption.m'), 'file') == 2 && ...
            exist(fullfile(p, 'runcpf.m'), 'file') == 2
        return;
    end
end
if isempty(user_path) && exist('mpoption', 'file') == 2 && exist('runcpf', 'file') == 2
    return;
end
error('run_all_validation:MATPOWER', ...
    'MATPOWER was not found. Pass its installation folder as MatpowerPath.');
end

function ensure_output_dir(dirname)
if exist(dirname, 'dir') ~= 7
    mkdir(dirname);
end
end

function opts = direct_solver_opts(cfg, lambda0, max_iter)
opts = struct();
opts.tol = 1e-8;
opts.max_iter = max_iter;
opts.verbose = 0;
opts.lambda0 = lambda0;
opts.warm_start_mode = cfg.DirectWarmStartMode;
opts.nash_kkt_tol = cfg.NashKktTol;
opts.nash_bracket_tol = cfg.NashBracketTol;
opts.nash_min_bisect = cfg.NashMinBisect;
opts.nash_max_bisect = cfg.NashMaxBisect;
opts.nash_early_stop = cfg.NashEarlyStop;
end

function mpct = make_target_case(mpcb)
mpct = mpcb;
define_constants;
mpct.bus(:, PD) = mpct.bus(:, PD) * 2;
mpct.bus(:, QD) = mpct.bus(:, QD) * 2;
mpct.gen(:, PG) = mpct.gen(:, PG) * 2;
end

function name = display_case_name(cname)
cname = char(cname);
switch lower(cname)
    case 'case18'
        name = 'IEEE-18';
    case 'case30'
        name = 'IEEE-30';
    case 'case57'
        name = 'IEEE-57';
    case 'case69'
        name = 'IEEE-69';
    case 'case85'
        name = 'IEEE-85';
    case 'case118'
        name = 'IEEE-118';
    case 'case141'
        name = 'IEEE-141';
    case 'case300'
        name = 'IEEE-300';
    case 'case1354pegase'
        name = 'PEGASE-1354';
    case 'case2736sp'
        name = 'SP-2736';
    case 'case3012wp'
        name = 'WP-3012';
    case 'case3375wp'
        name = 'WP-3375';
    case 'case6468rte'
        name = 'RTE-6468';
    case 'case8387pegase'
        name = 'PEGASE-8387';
    case 'case13659pegase'
        name = 'PEGASE-13659';
    otherwise
        name = cname;
end
end

function s = summarize_lu_rows(rows)
eL = [rows.err_lu];
eD = [rows.err_direct];
tL = [rows.time_lu];
tD = [rows.time_direct];
tC = [rows.time_cpf];
s.n_ok = numel(rows);
s.mean_err_lu = mean(eL);
s.mean_err_direct = mean(eD);
s.max_err_lu = max(eL);
s.max_err_direct = max(eD);
s.mean_time_lu = mean(tL);
s.mean_time_direct = mean(tD);
s.mean_time_cpf = mean(tC);
s.mean_speedup_direct_vs_cpf = mean(tC ./ tD);
s.mean_speedup_direct_vs_lu = mean(tL ./ tD);
end

function s = summarize_robustness(out)
case_names = out.case_names;
r = out.results;
s.case_names = case_names;
s.lambda0_list = out.lambda0_list;
s.perturb_list = out.perturb_list;
s.runs_per_system = numel(out.lambda0_list) * numel(out.perturb_list);
s.runs = zeros(1, numel(case_names));
s.success_pct = zeros(1, numel(case_names));
s.avg_newton = zeros(1, numel(case_names));
s.max_rel_err_pct = zeros(1, numel(case_names));
s.avg_time = zeros(1, numel(case_names));
for i = 1:numel(case_names)
    mask = strcmp(r.case_name, case_names{i});
    s.runs(i) = nnz(mask);
    s.success_pct(i) = mean(r.converged(mask)) * 100;
    s.avg_newton(i) = mean(r.n_newton(mask));
    s.max_rel_err_pct(i) = max(r.rel_err(mask)) * 100;
    s.avg_time(i) = mean(r.time_dir(mask));
end
end

function s = summarize_family_rows(rows)
s.n_cases = numel(rows);
s.direct_mean_rel_err_pct = mean([rows.err_direct_pct]);
s.opt_mean_rel_err_pct = mean([rows.err_opt_pct]);
s.rf_mean_rel_err_pct = mean([rows.err_rf_pct]);
s.direct_max_rel_err_pct = max([rows.err_direct_pct]);
s.opt_max_rel_err_pct = max([rows.err_opt_pct]);
s.rf_max_rel_err_pct = max([rows.err_rf_pct]);
s.opt_mean_time = mean([rows.time_opt_proxy]);
s.rf_mean_train_time = mean([rows.time_rf_train]);
s.rf_mean_pred_time = mean([rows.time_rf_predict]);
end

function s = summarize_paper_reproductions(pr)
s = struct();
s.song_s1_margin = pr.song2024.S1.eval.min_real_Jpf;
s.song_s3_jm = pr.song2024.S3.eval.min_real_JM;
s.su_num_samples = pr.su2021.config.NumSamples;
names = {pr.su2021.deterministic.name};
idx_bt = find(strcmp(names, 'BTELM'), 1);
idx_rf = find(strcmp(names, 'RF'), 1);
assert(~isempty(idx_bt) && ~isempty(idx_rf), 'Missing BTELM/RF rows in Su reproduction.');
s.su_bt_rmse = pr.su2021.deterministic(idx_bt).rmse;
s.su_rf_rmse = pr.su2021.deterministic(idx_rf).rmse;
idx_pi95 = find(abs([pr.su2021.prediction_intervals.nominal] - 0.95) < 1e-9, 1);
assert(~isempty(idx_pi95), 'Missing 95%% PI row in Su reproduction.');
s.su_pi95_picp = pr.su2021.prediction_intervals(idx_pi95).picp;
end

function assert_paper_reproduction_tables(pr, cfg)
song_txt = fileread(fullfile(cfg.TableDir, 'table_song2024_reproduction.tex'));
assert(has_text(song_txt, sprintf('%.4f', pr.song2024.S1.eval.min_real_Jpf)), ...
    'table_song2024_reproduction.tex S1 margin mismatch.');
assert(has_text(song_txt, sprintf('CVX/MOSEK available: %d/%d', ...
    pr.song2024.environment.cvx_available, pr.song2024.environment.mosek_available)), ...
    'table_song2024_reproduction.tex environment mismatch.');

su_txt = fileread(fullfile(cfg.TableDir, 'table_su2021_reproduction.tex'));
names = {pr.su2021.deterministic.name};
idx_bt = find(strcmp(names, 'BTELM'), 1);
idx_rf = find(strcmp(names, 'RF'), 1);
assert(has_text(su_txt, sprintf('%.4f', pr.su2021.deterministic(idx_bt).rmse)), ...
    'table_su2021_reproduction.tex BTELM RMSE mismatch.');
assert(has_text(su_txt, sprintf('%.4f', pr.su2021.deterministic(idx_rf).rmse)), ...
    'table_su2021_reproduction.tex RF RMSE mismatch.');
assert(exist(fullfile(cfg.FigDir, 'fig_su2021_bt_elm_reproduction.pdf'), 'file') == 2, ...
    'fig_su2021_bt_elm_reproduction.pdf is missing.');
end

function out = solve_jacobian_margin_proxy(mpcb, mpct, mpopt, lam_ref)
define_constants;
mpcb_i = ext2int(loadcase(mpcb));
mpct_i = ext2int(loadcase(mpct));
baseMVA = mpcb_i.baseMVA;
busb = mpcb_i.bus;
genb = mpcb_i.gen;
branchb = mpcb_i.branch;
bust = mpct_i.bus;
gent = mpct_i.gen;
[ref, pv, pq] = bustypes(busb, genb);
[Ybus, ~, ~] = makeYbus(baseMVA, busb, branchb);
Sb = makeSbus(baseMVA, busb, genb, mpopt, ones(size(busb, 1), 1));
St = makeSbus(baseMVA, bust, gent, mpopt, ones(size(busb, 1), 1));
dS = St - Sb;
V0 = busb(:, VM) .* exp(1j * pi/180 * busb(:, VA));
[Vbase, ok, ~] = newtonpf(Ybus, @(Vm) const_inj_local(Vm, Sb, size(busb, 1)), ...
    V0, ref, pv, pq, mpopt);
if ~ok
    error('Optimization proxy base PF failed.');
end
samples = unique(max(0, min(0.92 * lam_ref, lam_ref * [0.10 0.25 0.40 0.55 0.70 0.82 0.90])));
sigma = nan(size(samples));
V = Vbase;
valid = false(size(samples));
for i = 1:numel(samples)
    [Vtry, ok, ~] = newtonpf(Ybus, @(Vm) const_inj_local(Vm, Sb + samples(i) * dS, size(busb, 1)), ...
        V, ref, pv, pq, mpopt);
    if ok
        J = pf_jacobian_local(Ybus, Vtry, pv, pq);
        sigma(i) = svds(J, 1, 'smallest');
        V = Vtry;
        valid(i) = isfinite(sigma(i));
    end
end
lam = samples(valid);
sig = sigma(valid);
assert(numel(lam) >= 3, 'Optimization proxy has fewer than three valid Jacobian-margin samples.');
tail = max(1, numel(lam) - 3):numel(lam);
p = polyfit(lam(tail), sig(tail), 1);
if abs(p(1)) < 1e-12
    lambda_est = lam(end);
else
    lambda_est = -p(2) / p(1);
end
if ~isfinite(lambda_est) || lambda_est <= 0
    p = polyfit(lam, sig, 1);
    lambda_est = -p(2) / p(1);
end
lambda_est = max(0, lambda_est);
out.lambda_est = lambda_est;
out.lambda_samples = lam;
out.sigma_samples = sig;
out.fit_coeff = p;
end

function out = solve_data_driven_margin_proxy(mpcb, mpct, mpopt, lam_ref, n_train, n_test, n_trees, seed)
rng(seed, 'twister');
n_total = n_train + n_test;
features = zeros(n_total, 6);
labels = zeros(n_total, 1);
t_pred = zeros(n_test, 1);
for i = 1:n_total
    scaleP = 0.85 + 0.30 * rand();
    scaleQ = 0.85 + 0.30 * rand();
    scaleG = 0.90 + 0.20 * rand();
    [case_b, case_t] = perturb_loading_pair(mpcb, mpct, scaleP, scaleQ, scaleG);
    labels(i) = cpf_label(case_b, case_t, mpopt);
    features(i, :) = margin_features(case_b, scaleP, scaleQ, scaleG);
end
trainX = features(1:n_train, :);
trainY = labels(1:n_train);
testX = features(n_train + 1:end, :);
base_feature = margin_features(mpcb, 1.0, 1.0, 1.0);
if exist('TreeBagger', 'file') == 2
    mdl = TreeBagger(n_trees, trainX, trainY, 'Method', 'regression', ...
        'MinLeafSize', 3, 'OOBPrediction', 'off');
    model_name = 'TreeBagger-RF';
    for i = 1:n_test
        tic_pred = tic;
        predict(mdl, testX(i, :)); %#ok<NASGU>
        t_pred(i) = toc(tic_pred);
    end
    lambda_mean = predict(mdl, base_feature);
else
    mdl = fitrensemble(trainX, trainY, 'Method', 'Bag', 'NumLearningCycles', n_trees);
    model_name = 'fitrensemble-bag';
    for i = 1:n_test
        tic_pred = tic;
        predict(mdl, testX(i, :)); %#ok<NASGU>
        t_pred(i) = toc(tic_pred);
    end
    lambda_mean = predict(mdl, base_feature);
end
out.lambda_mean = lambda_mean;
out.lambda_ref = lam_ref;
out.n_train = n_train;
out.n_test = n_test;
out.mean_predict_time = mean(t_pred);
out.model_name = model_name;
end

function [case_b, case_t] = perturb_loading_pair(mpcb, mpct, scaleP, scaleQ, scaleG)
define_constants;
case_b = mpcb;
case_t = mpct;
case_t.bus(:, PD) = case_b.bus(:, PD) + scaleP * (mpct.bus(:, PD) - case_b.bus(:, PD));
case_t.bus(:, QD) = case_b.bus(:, QD) + scaleQ * (mpct.bus(:, QD) - case_b.bus(:, QD));
case_t.gen(:, PG) = case_b.gen(:, PG) + scaleG * (mpct.gen(:, PG) - case_b.gen(:, PG));
end

function lam = cpf_label(mpcb, mpct, mpopt)
mpopt_cpf = mpoption(mpopt, 'cpf.stop_at', 'NOSE', 'cpf.step', 0.05, ...
    'cpf.adapt_step', 1, 'cpf.step_max', 0.2);
res = runcpf(mpcb, mpct, mpopt_cpf);
assert(res.success, 'CPF label failed: %s', res.cpf.done_msg);
lam = res.cpf.lam(end);
end

function x = margin_features(mpc, scaleP, scaleQ, scaleG)
define_constants;
bus = mpc.bus;
gen = mpc.gen;
Pd = sum(bus(:, PD));
Qd = sum(bus(:, QD));
Pg = sum(gen(gen(:, GEN_STATUS) > 0, PG));
Vm = bus(:, VM);
x = [Pd, Qd, Pg, mean(Vm), min(Vm), scaleP + 0.1 * scaleQ + 0.01 * scaleG];
x = x ./ max(abs(x), 1);
end

function J = pf_jacobian_local(Ybus, V, pv, pq)
[dSbus_dVa, dSbus_dVm] = dSbus_dV(Ybus, V);
pvpq = [pv; pq];
J = [ real(dSbus_dVa(pvpq, pvpq)), real(dSbus_dVm(pvpq, pq));
      imag(dSbus_dVa(pq,   pvpq)), imag(dSbus_dVm(pq,   pq)) ];
end

function [S, dSd_dVm] = const_inj_local(~, S_const, nb)
S = S_const;
dSd_dVm = sparse(nb, nb);
end

function [mx_iter, mx_err] = lambda0_basin_stats(out, basin)
mx_iter = 0;
mx_err = 0;
for i = 1:numel(out.results)
    d = out.results(i);
    mask = d.lambda0 >= basin(1) & d.lambda0 <= basin(2);
    mx_iter = max(mx_iter, max(d.n_iter(mask)));
    mx_err = max(mx_err, max(d.rel_err_pct(mask)));
end
end

function out = run_base1_reference()
lambda0 = [0.5; 0.3];
lu_ref.lambda = [0.703; 0.877];
lu_ref.s = norm(lu_ref.lambda - lambda0, 2);
out.base_lambda0 = lambda0;
out.lu_ref = lu_ref;
out.note = 'Base1 reproduction is preserved for historical diagnostic context.';
end

function [lambda_lu, info] = solve_lu_ray_strict(mpcb, mpct, mpopt)
define_constants;
mpcb_i = ext2int(loadcase(mpcb));
mpct_i = ext2int(loadcase(mpct));

baseMVA = mpcb_i.baseMVA;
busb = mpcb_i.bus; genb = mpcb_i.gen; branchb = mpcb_i.branch;
bust = mpct_i.bus; gent = mpct_i.gen;

[~, pv, pq] = bustypes(busb, genb);
[Ybus, ~, ~] = makeYbus(baseMVA, busb, branchb);

Va0 = pi / 180 * busb(:, VA);
Vm0 = busb(:, VM);
npv = numel(pv); npq = numel(pq);
x0 = [Va0([pv; pq]); Vm0(pq); 0.0];
lb = [-2*pi*ones(npv + npq, 1); 0.01*ones(npq, 1); 0.0];
ub = [ 2*pi*ones(npv + npq, 1); 5.00*ones(npq, 1); 10.0];

opt = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
    'ConstraintTolerance', 1e-8, 'OptimalityTolerance', 1e-7, ...
    'StepTolerance', 1e-9);
if size(busb, 1) > 2000
    opt.MaxIterations = 20;
    opt.MaxFunctionEvaluations = 3000;
elseif size(busb, 1) > 1000
    opt.MaxIterations = 30;
    opt.MaxFunctionEvaluations = 5000;
elseif size(busb, 1) > 300
    opt.MaxIterations = 40;
    opt.MaxFunctionEvaluations = 8000;
else
    opt.MaxIterations = 120;
    opt.MaxFunctionEvaluations = 20000;
end

obj = @(x) -x(end);
nonl = @(x) lu_nlcon(x, Ybus, busb, genb, bust, gent, baseMVA, pv, pq, mpopt);
[x, ~, exitflag, output] = fmincon(obj, x0, [], [], [], [], lb, ub, nonl, opt);

lambda_lu = x(end);
info.exitflag = exitflag;
info.iterations = output.iterations;
info.converged = exitflag > 0;
end

function [c, ceq] = lu_nlcon(x, Ybus, busb, genb, bust, gent, baseMVA, pv, pq, mpopt)
define_constants;
s = x(end);
npv = numel(pv); npq = numel(pq);

Va = pi / 180 * busb(:, VA);
Vm = busb(:, VM);
Va([pv; pq]) = x(1:npv + npq);
Vm(pq) = x(npv + npq + 1:npv + 2*npq);
V = Vm .* exp(1j * Va);

bus = busb;
gen = genb;
bus(:, PD) = busb(:, PD) + s * (bust(:, PD) - busb(:, PD));
bus(:, QD) = busb(:, QD) + s * (bust(:, QD) - busb(:, QD));
gen(:, PG) = genb(:, PG) + s * (gent(:, PG) - genb(:, PG));
gen(:, QG) = genb(:, QG) + s * (gent(:, QG) - genb(:, QG));

Sbus = makeSbus(baseMVA, bus, gen, mpopt, Vm);
mis = V .* conj(Ybus * V) - Sbus;
ceq = [real(mis([pv; pq])); imag(mis(pq))];
c = [];
end

function txt = sci_tex(x, nd)
if ~isfinite(x)
    txt = '\mathrm{N/A}';
    return;
end
if x == 0
    txt = '0';
    return;
end
ex = floor(log10(abs(x)));
mant = x / 10^ex;
txt = sprintf(['%0.', num2str(nd), 'f\\times10^{%d}'], mant, ex);
end

function macro(fid, name, fmt, value)
if has_text(fmt, '%s')
    val = value;
else
    val = sprintf(fmt, value);
end
fprintf(fid, '\\newcommand{\\%s}{%s}\n', name, val);
end

function tf = has_text(txt, pattern)
tf = ~isempty(strfind(txt, pattern)); %#ok<STREMP>
end

function guard_fid(fid, fn)
if fid < 0
    error('Could not open %s for writing.', fn);
end
end

function v = getfield_default(s, f, default)
if isfield(s, f) && ~isempty(s.(f))
    v = s.(f);
else
    v = default;
end
end

function set_transparent_legend(leg)
try
    leg.BoxFace.ColorType = 'truecoloralpha';
    leg.BoxFace.ColorData = uint8([255 255 255 220].');
catch
end
leg.TextColor = 'black';
leg.EdgeColor = 'black';
end


%% ---------------- Q-limited OPF-DM vs Direct vs CPF --------------------

function out = run_opf_dm_validation(cfg)
case_list = cfg.OpfDmCases;
n_cases   = numel(case_list);

mpopt_q = mpoption('out.all', 0, 'verbose', 0, ...
    'pf.enforce_q_lims', 1, 'cpf.enforce_q_lims', 1);

rows = repmat(struct( ...
    'case_name', '', 'display_name', '', 'n_bus', nan, ...
    'lambda_cpf', nan, 'lambda_opfdm', nan, 'lambda_direct', nan, ...
    'lambda_direct_hard', nan, 'lambda_direct_trial', nan, 'direct_residual_inf', nan, ...
    'err_opfdm', nan, 'err_direct', nan, 'diff_opfdm_direct', nan, ...
    'time_cpf', nan, 'time_opfdm', nan, 'time_direct', nan, ...
    'steps_cpf', nan, 'iter_opfdm', nan, 'iter_direct', nan, ...
    'cpf_converged', false, 'opfdm_converged', false, 'direct_converged', false, ...
    'cpf_bif_type', '', 'cpf_done_msg', '', 'cpf_attempts', [], ...
    'opfdm_bif_type', '', 'direct_bif_type', '', ...
    'direct_event_message', '', 'unbounded_pv_buses', [], 'fixed_q_pv_buses', [], ...
    'direct_lambda0_start', nan, 'direct_lambda0', nan, 'direct_lambda0_path', '', ...
    'direct_lambda0_attempts', [], 'direct_warm_seconds', nan, 'direct_pf_attempts', nan, ...
    'direct_gamma_fallback', false, 'direct_event_q_fraction', nan, ...
    'direct_bus', nan, 'direct_a', nan, 'direct_beta', nan, ...
    'scaled_comp_opfdm', nan, 'control_err_opfdm', nan, 'lambda_opfdm_trial', nan, ...
    'cpf_ref_changed', false, 'model_note', '', ...
    'critical_bus_ext', 0, 'n_lisb', nan, 'n_lidb', nan, ...
    'pf_err_opfdm', nan, 'comp_err_opfdm', nan, 'eps_final_opfdm', nan, ...
    'speedup_direct_vs_cpf', nan, 'speedup_direct_vs_opfdm', nan, 'speedup_opfdm_vs_cpf', nan, ...
    'status', 'ok'), n_cases, 1);

fprintf('\n=== Q-limited (LIB + SNB) comparison: CPF vs OPF-DM vs Direct ===\n');
validateattributes(cfg.OpfDmWorkers,{'numeric'},{'scalar','real','finite','positive','integer'});
workers=min(cfg.OpfDmWorkers,n_cases);
if workers>1
    pool=gcp('nocreate');
    if isempty(pool)
        pool=parpool('Processes',workers);
        closePool=onCleanup(@() delete(pool)); %#ok<NASGU>
    elseif ~isa(pool,'parallel.ProcessPool') || pool.NumWorkers~=workers
        error('Use a local process pool of the requested size or start a fresh MATLAB session.');
    end
    % Queue the larger cases first. Only the client writes the checkpoint.
    order=n_cases:-1:1;
    futures(1,n_cases)=parallel.FevalFuture;
    for j=1:n_cases
        k=order(j);
        futures(j)=parfeval(pool,@run_q_worker,1,case_list{k},cfg,mpopt_q,rows(k));
    end
    cancelPending=onCleanup(@() cancel(futures)); %#ok<NASGU>
end
for j=1:n_cases
    if workers>1
        [slot,result]=fetchNext(futures);
        k=order(slot);
        rows(k)=result;
        fprintf('[%d/%d] %s: %s, Direct %s, lambda %.10g\n', ...
            j,n_cases,case_list{k},result.status,result.direct_bif_type,result.lambda_direct);
    else
        k=j;
        rows(k)=run_q_case(case_list{k},cfg,mpopt_q,rows(k));
    end
    checkpoint.rows      = rows; %#ok<NASGU>
    checkpoint.case_list = case_list; %#ok<NASGU>
    save(fullfile(cfg.DataDir, 'opf_dm_compare_checkpoint.mat'), 'checkpoint', '-v7');
end

out = struct();
out.rows      = rows;
out.workers = workers;
out.case_list = case_list;
out.direct_gamma = cfg.OpfDmDirectGamma;
out.direct_scope = ['Quintic control at finite-range non-reference PV buses; ', ...
    'unbounded Q retains PV control, fixed Q uses PQ, and REF Q is unrestricted for all methods.'];
out.summary   = summarize_opf_dm_rows(rows);
end

function row=run_q_worker(cname,cfg,mpopt_q,row)
% Avoid nested numerical threading and restore settings on a reused pool.
previous=maxNumCompThreads(1);
restoreThreads=onCleanup(@() maxNumCompThreads(previous)); %#ok<NASGU>
stream=rng;
restoreRng=onCleanup(@() rng(stream)); %#ok<NASGU>
rng(cfg.Seed,'twister');
row=run_q_case(cname,cfg,mpopt_q,row);
end

function row=run_q_case(cname,cfg,mpopt_q,row)
    row.case_name    = cname;
    row.display_name = display_case_name(cname);
    fprintf('Testing %s ... ', cname);
    try
        mpcb = loadcase(cname);
        mpct = make_target_case(mpcb);
        % Match the direct model: the reference voltage is fixed and its Q
        % output can balance the network without triggering a control change.
        [mpcb, mpct] = unlimit_reference_q(mpcb, mpct);
        [mpcb, mpct, regulated, q_scope] = prepare_pv_q_limits(mpcb, mpct, struct());
        row.unbounded_pv_buses = q_scope.unbounded_buses;
        row.fixed_q_pv_buses = q_scope.fixed_q_buses;
        row.n_bus = size(mpcb.bus, 1);

        % Q-limited MATPOWER CPF (LIB + SNB reference)
        [lam_cpf, t_cpf, steps_cpf, cpf_bif, cpf_msg, cpf_ok, ref_changed, ...
            ref_orig, ref_end, attempts] = opf_dm_cpf_qlim(mpcb, mpct, mpopt_q);
        row.lambda_cpf      = lam_cpf;
        row.time_cpf        = t_cpf;
        row.steps_cpf       = steps_cpf;
        row.cpf_bif_type    = cpf_bif;
        row.cpf_done_msg    = cpf_msg;
        row.cpf_attempts    = attempts;
        row.cpf_converged   = cpf_ok;
        row.cpf_ref_changed = ref_changed;
        if ~cpf_ok, row.status = 'CPF did not reach a terminal point'; end

        % Complementarity OPF-DM
        opts_opfdm = struct('solver', cfg.OpfDmSolver, 'verbose', 0);
        if strcmpi(cname,'case13659pegase')
            % Avoid the low-loading local solution of the relaxed restart sequence.
            opts_opfdm.cost_mult = 100;
            opts_opfdm.step_control = 0;
            opts_opfdm.eps_sched = 1e-8;
            opts_opfdm.remove_sentinel_bounds = true;
        end
        res_q = solve_opf_dm(mpcb, mpct, mpopt_q, opts_opfdm);
        row.lambda_opfdm_trial = res_q.lam_c;
        row.scaled_comp_opfdm = res_q.scaled_comp_err;
        row.control_err_opfdm = res_q.control_err;
        if res_q.success
            row.lambda_opfdm = res_q.lam_c;
        else
            row.status = 'OPF-DM failed final feasibility or convergence checks';
        end
        row.time_opfdm       = res_q.elapsed;
        row.iter_opfdm       = res_q.iterations;
        row.opfdm_converged  = res_q.success;
        row.opfdm_bif_type   = res_q.bif_type;
        row.critical_bus_ext = res_q.critical_bus_ext;
        row.n_lisb           = res_q.n_lisb;
        row.n_lidb           = res_q.n_lidb;
        row.pf_err_opfdm     = res_q.pf_err;
        row.comp_err_opfdm   = res_q.comp_err;
        row.eps_final_opfdm  = res_q.eps_final;
        row.err_opfdm        = abs(row.lambda_opfdm - row.lambda_cpf);
        if row.cpf_converged && row.opfdm_converged
            row.speedup_opfdm_vs_cpf = row.time_cpf / row.time_opfdm;
        end

        % Direct quintic Q-V fold and independent hard-event classification
        opts_dir = direct_solver_opts(cfg, 1.0, 50);
        % Same loading-target policy for all networks. The contact screen
        % below is used only after convergence, in the hard-event check.
        opts_dir.adaptive_lambda0 = true;
        opts_dir.event_q_fraction = 0.02;
        if strcmpi(cname,'case2736sp')
            opts_dir.event_q_fraction = 0.03;
        end
        row.direct_lambda0_start = opts_dir.lambda0;
        row.direct_event_q_fraction = opts_dir.event_q_fraction;
        opts_dir.model = 'smooth';
        opts_dir.gamma = cfg.OpfDmDirectGamma;
        opts_dir.regulated_buses = regulated;
        t_dir = tic;
        [lam_direct, ~, info_direct] = direct_nose_point(mpcb, mpct, mpopt_q, opts_dir);
        row.time_direct      = toc(t_dir);
        row.direct_lambda0 = info_direct.lambda0_used;
        row.direct_lambda0_attempts = info_direct.lambda0_attempts;
        % Bracket even a single target so readtable infers text for this column.
        row.direct_lambda0_path = ['[' strjoin(compose('%.8g', ...
            [info_direct.lambda0_attempts.target]), ' -> ') ']'];
        row.direct_warm_seconds = info_direct.warm_start_time;
        row.direct_pf_attempts = info_direct.total_pf_attempts;
        row.direct_gamma_fallback = info_direct.gamma_fallback.used;
        if numel(info_direct.lambda0_attempts) > 1
            fprintf('Direct lambda0 %s | ', row.direct_lambda0_path);
        end
        row.lambda_direct_trial = lam_direct;
        row.direct_residual_inf = info_direct.residual_history(end);
        row.iter_direct      = info_direct.total_newton_iterations;
        row.direct_converged = logical(getfield_default(info_direct, 'converged', false));
        if row.direct_converged
            row.lambda_direct = lam_direct;
        else
            row.status = 'Direct smooth Newton did not converge';
        end
        row.direct_bif_type  = info_direct.critical_event.type;
        if ismember(row.direct_bif_type, {'LIB', 'SNB'})
            row.lambda_direct_hard = info_direct.critical_event.lambda;
            row.direct_bus = info_direct.critical_event.bus;
            row.direct_a = info_direct.critical_event.a;
            row.direct_beta = info_direct.critical_event.beta;
        end
        row.direct_event_message = info_direct.critical_event.message;

        % Errors (against Q-limited CPF) & speedups
        row.err_direct        = abs(row.lambda_direct - row.lambda_cpf);
        row.diff_opfdm_direct = abs(row.lambda_opfdm  - row.lambda_direct);
        if row.direct_converged && row.cpf_converged
            row.speedup_direct_vs_cpf = row.time_cpf / row.time_direct;
        end
        if row.direct_converged && row.opfdm_converged
            row.speedup_direct_vs_opfdm = row.time_opfdm / row.time_direct;
        end

         note_str = '';
        if row.cpf_converged && row.opfdm_converged && row.err_opfdm > 1e-3
            if ref_changed
                note_str = sprintf(' [Note: CPF switched REF bus (%d->%d)]', ref_orig, ref_end);
            else
                note_str = ' [Note: CPF and OPF-DM terminal loadings differ]';
            end
        end
        row.model_note = strtrim(note_str);

        dir_tag = row.direct_bif_type;
        if isempty(dir_tag), dir_tag = '-'; end
        fprintf('CPF=%.4f(%s, %.2fs) | OPF-DM=%.4f(%s, err=%.2e, %.2fs) | Direct=%.4f(%s, err=%.2e, %.2fs)%s\n', ...
            row.lambda_cpf, row.cpf_bif_type, row.time_cpf, ...
            row.lambda_opfdm, row.opfdm_bif_type, row.err_opfdm, row.time_opfdm, ...
            row.lambda_direct, dir_tag, row.err_direct, row.time_direct, note_str);
        if ~row.direct_converged
            fprintf('  Direct trial lambda=%.9g, augmented residual %.3e.\n', ...
                row.lambda_direct_trial, row.direct_residual_inf);
        end
    catch ME
        row.status = ['failed: ' ME.message];
        fprintf('FAILED: %s\n', ME.message);
    end

end

function [base, target] = unlimit_reference_q(base, target)
define_constants;
refs = base.bus(base.bus(:, BUS_TYPE) == REF, BUS_I);
base_gen = ismember(base.gen(:, GEN_BUS), refs);
target_gen = ismember(target.gen(:, GEN_BUS), refs);
large_q = 1e6 * base.baseMVA;
base.gen(base_gen, QMIN) = -large_q;
base.gen(base_gen, QMAX) = large_q;
target.gen(target_gen, QMIN) = -large_q;
target.gen(target_gen, QMAX) = large_q;
end

function [lam_max, t_final, steps, bif_type, done_msg, ok, ref_changed, ref_orig, ref_end, attempts] = ...
    opf_dm_cpf_qlim(mpcb, mpct, mpopt_q)

mpopt_cpf = mpoption(scalability_cpf_options(mpopt_q), ...
    'cpf.enforce_q_lims', 1, ...
    'pf.enforce_q_lims', 1, ...
    'cpf.q_lims_tol', 1e-7);

[res, t_final, attempts, bif_type] = cpf_nose_with_retry(mpcb, mpct, mpopt_cpf);
done_msg = attempts(end).message;
steps = attempts(end).steps;
ok = ismember(bif_type, {'SNB', 'LIB'});
lam_max = nan;
if ok
    lam_max = res.cpf.lam(end);
end
define_constants;
ref_orig = mpcb.bus(mpcb.bus(:, BUS_TYPE) == REF, BUS_I);
ref_end  = res.bus(res.bus(:, BUS_TYPE) == REF, BUS_I);
if ~isempty(ref_orig), ref_orig = ref_orig(1); else, ref_orig = nan; end
if ~isempty(ref_end),  ref_end  = ref_end(1);  else, ref_end  = nan; end
ref_changed = isfinite(ref_orig) && isfinite(ref_end) && (ref_orig ~= ref_end);
end

function s = summarize_opf_dm_rows(rows)
ok_cpf = [rows.cpf_converged] & isfinite([rows.lambda_cpf]);
% A failed CPF leaves both independent solves usable for their own comparison.
ok_opfdm  = [rows.opfdm_converged] & isfinite([rows.lambda_opfdm]);
ok_direct = [rows.direct_converged] & isfinite([rows.lambda_direct]) & ...
    ismember({rows.direct_bif_type}, {'LIB', 'SNB'});
opf_cpf = ok_opfdm & ok_cpf;
direct_cpf = ok_direct & ok_cpf;
direct_opf = ok_direct & ok_opfdm;

s = struct();
s.n_total     = numel(rows);
s.n_ok_cpf    = nnz(ok_cpf);
s.n_ok_opfdm  = nnz(ok_opfdm);
s.n_ok_direct = nnz(ok_direct);
s.n_converged_direct = nnz([rows.direct_converged]);
s.n_ok_all3   = nnz(ok_cpf & direct_opf);

s.mean_time_cpf    = mean([rows(ok_cpf).time_cpf]);
s.mean_time_opfdm  = mean([rows(ok_opfdm).time_opfdm]);
s.mean_time_direct = mean([rows(ok_direct).time_direct]);
s.n_cpf_lib    = nnz(strcmp({rows(ok_cpf).cpf_bif_type}, 'LIB'));
s.n_cpf_snb    = nnz(strcmp({rows(ok_cpf).cpf_bif_type}, 'SNB'));
s.n_opfdm_lisb = nnz(strcmp({rows(ok_opfdm).opfdm_bif_type}, 'LIB'));
s.n_opfdm_snb  = nnz(strcmp({rows(ok_opfdm).opfdm_bif_type}, 'SNB'));

s.mean_err_opfdm = mean([rows(opf_cpf).err_opfdm]);
s.max_err_opfdm = nan;
if any(opf_cpf), s.max_err_opfdm = max([rows(opf_cpf).err_opfdm]); end
s.mean_err_direct = mean([rows(direct_cpf).err_direct]);
s.max_err_direct = nan;
if any(direct_cpf), s.max_err_direct = max([rows(direct_cpf).err_direct]); end
s.mean_speedup_opfdm_vs_cpf = mean([rows(opf_cpf).speedup_opfdm_vs_cpf]);
s.mean_speedup_direct_vs_cpf = mean([rows(direct_cpf).speedup_direct_vs_cpf]);
s.mean_diff_opfdm_direct = mean([rows(direct_opf).diff_opfdm_direct]);
s.mean_speedup_direct_vs_opfdm = mean([rows(direct_opf).speedup_direct_vs_opfdm]);
end

function out = run_avalos2009_reference()

out = struct();
out.paper = 'Avalos, Canizares, Milano & Conejo, IEEE TCAS-I, vol. 56, no. 1, pp. 210-223, 2009';
out.table1_ref = struct( ...
    'lisb_opfdm_lam',      4.4966, ...
    'lisb_cpf_lam',        4.5049, ...
    'snb_qlim_opfdm_lam',  1.9046, ...
    'snb_qlim_cpf_lam',    1.9081, ...
    'snb_noqlim_opfdm_lam', 11.1141, ...
    'snb_noqlim_cpf_lam',   11.1330);
out.note = 'Six-bus test system Table I reference values (Avalos et al., 2009).';
end

function write_opf_dm_table(out, cfg)
fn = fullfile(cfg.TableDir, 'table_opf_dm_direct_cpf.tex');
fid = fopen(fn, 'w');
guard_fid(fid, fn);
fprintf(fid, '%% Auto-generated by run_all_validation.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n\\scriptsize\n\\setlength{\\tabcolsep}{2.0pt}\n');
fprintf(fid, '\\caption{Q-Limited CPF and OPF-DM Compared with the Smooth Direct Fold on %d Systems}\n', numel(out.rows));
fprintf(fid, '\\label{tab:opf_dm_direct_cpf}\n');
fprintf(fid, '\\resizebox{\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrrrrrrrrrr}\n\\hline\n');
fprintf(fid, 'System & Buses & Types (CPF/OPF-DM/Direct) & $\\lambda_{\\mathrm{CPF}}$ & $\\lambda_{\\mathrm{OPF\\text{-}DM}}$ & $\\lambda_{\\gamma}$ & $t_{\\mathrm{CPF}}$ (s) & $t_{\\mathrm{OPF\\text{-}DM}}$ (s) & $t_{\\mathrm{Direct}}$ (s) & $|\\Delta\\lambda|_{\\mathrm{OPF\\text{-}DM}}$ & $|\\Delta\\lambda|_{\\mathrm{Direct}}$ & Iter. OPF-DM \\\\\n');
fprintf(fid, '\\hline\n');
rows = out.rows;
for i = 1:numel(rows)
    btype = strjoin({rows(i).cpf_bif_type, rows(i).opfdm_bif_type, ...
        rows(i).direct_bif_type}, '/');
    fprintf(fid, '%-12s & %5d & %-4s & %s & %.4f & %.4f & %s & %.3f & %.3f & $%s$ & $%s$ & %3d \\\\\n', ...
        rows(i).display_name, round(rows(i).n_bus), btype, ...
        q_table_entry(rows(i).cpf_converged, rows(i).lambda_cpf, '%.4f'), rows(i).lambda_opfdm, rows(i).lambda_direct, ...
        q_table_entry(rows(i).cpf_converged, rows(i).time_cpf, '%.3f'), rows(i).time_opfdm, rows(i).time_direct, ...
        sci_tex(rows(i).err_opfdm, 2), sci_tex(rows(i).err_direct, 2), ...
        round(rows(i).iter_opfdm));
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize OPF-DM implements Avalos et al. (2009) Eq.~(15) complementarity model solved via sparse MIPS.}\\\\\n');
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Direct uses quintic control with $\\gamma=%.3g$ p.u.; reference-bus Q limits are disabled for all three methods.}\\\\\n', out.direct_gamma);
fprintf(fid, '\\multicolumn{12}{l}{\\footnotesize Summary: mean $|\\Delta\\lambda|_{\\mathrm{OPF\\text{-}DM}}=%s$, mean $|\\Delta\\lambda|_{\\mathrm{Direct}}=%s$ over classified Direct cases.}\n', ...
    sci_tex(out.summary.mean_err_opfdm, 3), sci_tex(out.summary.mean_err_direct, 3));
fprintf(fid, '\\end{tabular}\n}\n\\end{table}\n');
fclose(fid);
end

function write_q_csv(out,cfg)
t=struct2table(out.rows,'AsArray',true);
t(:,{'cpf_attempts','direct_lambda0_attempts','unbounded_pv_buses','fixed_q_pv_buses'})=[];
writetable(t,fullfile(cfg.TableDir,'table_opf_dm_direct_cpf.csv'));
end

function txt = q_table_entry(ok, value, fmt)
txt = '--';
if ok && isfinite(value), txt = sprintf(fmt, value); end
end

function write_paper_q_table(out,cfg)
fn=fullfile(cfg.TableDir,'table_III.tex');
fid=fopen(fn,'w');
guard_fid(fid,fn);
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%% Generated by run_all_validation.m\n');
fprintf(fid,'\\begin{table*}[t]\n\\centering\\scriptsize\n');
fprintf(fid,'\\caption{Q-limited CPF, complementarity-constrained OPF and the smooth direct solver ($\\gamma=%.3g$ p.u.)}\n',out.direct_gamma);
fprintf(fid,'\\label{tab:q_limited_comparison}\n\\begin{tabular}{lrrrrrrrrr}\\hline\n');
fprintf(fid,'System & Buses & CPF $\\lambda^*$ & OPF $\\lambda^*$ & Direct $\\lambda_{\\gamma}^*$ & $t_{\\rm CPF}$ (s) & $t_{\\rm OPF}$ (s) & $t_{\\rm Direct}$ (s) & CPF/Direct & OPF/Direct \\\\\n\\hline\n');
for r=out.rows(:)'
    fprintf(fid,'%s & %d & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n', ...
        r.display_name, r.n_bus, ...
        q_table_entry(r.cpf_converged, r.lambda_cpf, '%.4f'), ...
        q_table_entry(r.opfdm_converged, r.lambda_opfdm, '%.4f'), ...
        q_table_entry(r.direct_converged, r.lambda_direct, '%.4f'), ...
        q_table_entry(r.cpf_converged, r.time_cpf, '%.3f'), ...
        q_table_entry(r.opfdm_converged, r.time_opfdm, '%.3f'), ...
        q_table_entry(r.direct_converged, r.time_direct, '%.3f'), ...
        q_table_entry(r.cpf_converged && r.direct_converged, r.speedup_direct_vs_cpf, '%.1f$\\times$'), ...
        q_table_entry(r.opfdm_converged && r.direct_converged, r.speedup_direct_vs_opfdm, '%.1f$\\times$'));
end
fprintf(fid,'\\hline\\end{tabular}\\par\n');
fprintf(fid,'\\parbox{0.96\\linewidth}{Reference-bus reactive limits are disabled. The direct column reports the smooth fold. Hard-event checks are local and do not establish first-event ordering. Times include direct classification. A dash indicates an unavailable result or comparison.}\n');
fprintf(fid,'\\end{table*}\n');
end

