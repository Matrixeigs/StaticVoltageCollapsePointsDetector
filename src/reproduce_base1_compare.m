function out = reproduce_base1_compare()
%REPRODUCE_BASE1_COMPARE  Reproduce Base1 and benchmark all cases in main.tex.
% Part A: reproduce Lu 1995 two-bus nearest-SNBP example.
% Part B: for all benchmark cases listed in main.tex, compare:
%   (i) strict Lu ray-optimization method, and
%   (ii) our direct KKT/Newton method,
% against MATPOWER CPF reference in terms of time and lambda accuracy.

out.base1 = run_base1_example();
out.maintex = run_maintex_case_benchmark();

cpf_root = fileparts(fileparts(mfilename('fullpath')));
save(fullfile(cpf_root, 'data', 'base1_compare.mat'), 'out');
fprintf('\nSaved: base1_compare.mat\n');
end

function out = run_base1_example()
lambda0 = [0.5; 0.3];
lu_ref.lambda = [0.703; 0.877];
lu_ref.s = norm(lu_ref.lambda - lambda0, 2);

obj = @(th) inner_solve_theta(th, lambda0);
th_grid = linspace(1e-4, pi/2 - 1e-4, 240);
s_grid = arrayfun(obj, th_grid);
[~, i0] = min(s_grid);
th_lo = th_grid(max(1, i0 - 3));
th_hi = th_grid(min(numel(th_grid), i0 + 3));
opts = optimset('TolX', 1e-12, 'Display', 'off');
[th_star, ~] = fminbnd(obj, th_lo, th_hi, opts);

n_star = [cos(th_star); sin(th_star)];
[~, z_star, info] = solve_direct_ray(lambda0, n_star);
lambda_star = lambda0 + z_star(5) * n_star;

out.base_lambda0 = lambda0;
out.lu_ref = lu_ref;
out.theta_star = th_star;
out.n_star = n_star;
out.lambda_star = lambda_star;
out.s_star = z_star(5);
out.direct_info = info;
out.err_lambda_inf = norm(lambda_star - lu_ref.lambda, inf);
out.err_s_abs = abs(z_star(5) - lu_ref.s);

fprintf('\n=== Base1 Reproduction (2-bus example) ===\n');
fprintf('Base point lambda0 = [%.4f, %.4f]^T\n', lambda0(1), lambda0(2));
fprintf('Reference (Lu 1995): lambda* = [%.4f, %.4f]^T, s*=%.4f\n', ...
    lu_ref.lambda(1), lu_ref.lambda(2), lu_ref.s);
fprintf('Our direct-KKT result: lambda* = [%.6f, %.6f]^T, s*=%.6f\n', ...
    lambda_star(1), lambda_star(2), z_star(5));
fprintf('Direction n* = [%.6f, %.6f]^T (theta=%.6f rad)\n', ...
    n_star(1), n_star(2), th_star);
fprintf('Errors: ||Delta lambda*||_inf = %.3e, |Delta s*| = %.3e\n', ...
    out.err_lambda_inf, out.err_s_abs);
fprintf('Direct iterations = %d, converged = %d\n', info.iters, info.converged);
end

function out = run_maintex_case_benchmark()
if exist('mpoption', 'file') ~= 2 || exist('runcpf', 'file') ~= 2
    local_mp = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'matpower');
    if exist(local_mp, 'dir') == 7
        addpath(genpath(local_mp));
    end
end
assert(exist('mpoption', 'file') == 2 && exist('runcpf', 'file') == 2, ...
    'MATPOWER is not on the MATLAB path. Prefer run_all_validation(''MatpowerPath'', ...).');

case_list = {'case18','case30','case57','case69','case85','case118','case141', ...
             'case300','case1354pegase','case2736sp','case3012wp','case3375wp'};
n_cases = numel(case_list);

mpopt = mpoption('out.all',0,'verbose',0,'pf.enforce_q_lims',0);
mpopt_cpf = mpoption(mpopt, 'cpf.stop_at','NOSE','cpf.step',0.02, ...
                            'cpf.adapt_step',1,'cpf.step_max',0.1);

rows = repmat(struct( ...
    'case_name','', 'n_bus',nan, ...
    'lambda_cpf',nan, 'lambda_lu',nan, 'lambda_direct',nan, ...
    'err_lu',nan, 'err_direct',nan, ...
    'time_cpf',nan, 'time_lu',nan, 'time_direct',nan, ...
    'iter_lu',nan, 'iter_direct',nan, ...
    'lu_converged',false, 'direct_converged',false, ...
    'speedup_direct_vs_cpf',nan, 'speedup_direct_vs_lu',nan, ...
    'status','ok'), n_cases, 1);

fprintf('\n=== main.tex Cases: Lu vs Direct (with CPF reference) ===\n');
fprintf('%-14s %6s %10s %10s %10s %10s %10s %10s %11s %11s %8s %8s\n', ...
    'Case','Bus','lam_lu','lam_direct','lam_cpf','t_lu','t_direct','t_cpf', ...
    'err_lu','err_direct','itLu','itD');

for k = 1:n_cases
    cname = case_list{k};
    rows(k).case_name = cname;

    try
        mpcb = loadcase(cname);
        rows(k).n_bus = size(mpcb.bus,1);
        mpct = mpcb;
        mpct.bus(:,3) = mpct.bus(:,3) * 2;
        mpct.bus(:,4) = mpct.bus(:,4) * 2;
        mpct.gen(:,2) = mpct.gen(:,2) * 2;

        t0 = tic;
        res_cpf = runcpf(mpcb, mpct, mpopt_cpf);
        rows(k).time_cpf = toc(t0);
        rows(k).lambda_cpf = res_cpf.cpf.lam(end);

        t1 = tic;
        [lam_lu, info_lu] = solve_lu_ray_strict(mpcb, mpct, mpopt);
        rows(k).time_lu = toc(t1);
        rows(k).lambda_lu = lam_lu;
        rows(k).iter_lu = info_lu.iterations;
        rows(k).lu_converged = info_lu.converged;

        direct_opts = struct('tol',1e-8,'max_iter',50,'verbose',0,'lambda0',1.0);
        t2 = tic;
        [lam_direct, ~, info_direct] = direct_nose_point(mpcb, mpct, mpopt, direct_opts);
        rows(k).time_direct = toc(t2);
        rows(k).lambda_direct = lam_direct;
        rows(k).iter_direct = info_direct.n_iter;
        rows(k).direct_converged = info_direct.converged;

        rows(k).err_lu = abs(rows(k).lambda_lu - rows(k).lambda_cpf);
        rows(k).err_direct = abs(rows(k).lambda_direct - rows(k).lambda_cpf);
        rows(k).speedup_direct_vs_cpf = rows(k).time_cpf / rows(k).time_direct;
        rows(k).speedup_direct_vs_lu = rows(k).time_lu / rows(k).time_direct;

        fprintf('%-14s %6d %10.4f %10.4f %10.4f %10.3f %10.3f %10.3f %11.2e %11.2e %8d %8d\n', ...
            cname, rows(k).n_bus, rows(k).lambda_lu, rows(k).lambda_direct, rows(k).lambda_cpf, ...
            rows(k).time_lu, rows(k).time_direct, rows(k).time_cpf, rows(k).err_lu, ...
            rows(k).err_direct, rows(k).iter_lu, rows(k).iter_direct);

    catch ME
        rows(k).status = ['failed: ' ME.message];
        fprintf('%-14s   FAILED: %s\n', cname, ME.message);
    end

    % Checkpoint after each case to avoid losing long-run progress.
    out.rows = rows;
    out.case_list = case_list;
    save(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', 'base1_compare_checkpoint.mat'), 'out');
end

out.rows = rows;
out.case_list = case_list;

valid = strcmp({rows.status}, 'ok');
if any(valid)
    eL = [rows(valid).err_lu];
    eD = [rows(valid).err_direct];
    tL = [rows(valid).time_lu];
    tD = [rows(valid).time_direct];
    tC = [rows(valid).time_cpf];

    out.summary.n_ok = nnz(valid);
    out.summary.mean_err_lu = mean(eL);
    out.summary.mean_err_direct = mean(eD);
    out.summary.max_err_lu = max(eL);
    out.summary.max_err_direct = max(eD);
    out.summary.mean_time_lu = mean(tL);
    out.summary.mean_time_direct = mean(tD);
    out.summary.mean_time_cpf = mean(tC);
    out.summary.mean_speedup_direct_vs_cpf = mean(tC ./ tD);
    out.summary.mean_speedup_direct_vs_lu = mean(tL ./ tD);

    fprintf('\nSummary over %d successful cases:\n', out.summary.n_ok);
    fprintf('  mean |lambda_lu-lambda_cpf| = %.3e\n', out.summary.mean_err_lu);
    fprintf('  mean |lambda_direct-lambda_cpf| = %.3e\n', out.summary.mean_err_direct);
    fprintf('  max  |lambda_lu-lambda_cpf| = %.3e\n', out.summary.max_err_lu);
    fprintf('  max  |lambda_direct-lambda_cpf| = %.3e\n', out.summary.max_err_direct);
    fprintf('  mean speedup direct vs lu       = %.2fx\n', out.summary.mean_speedup_direct_vs_lu);
    fprintf('  mean speedup direct vs cpf      = %.2fx\n', out.summary.mean_speedup_direct_vs_cpf);
end
end

function [lambda_lu, info] = solve_lu_ray_strict(mpcb, mpct, mpopt)
% Strict Lu-style ray optimization for a fixed loading direction.
% max s  s.t. PF(x, s) = 0, with x = [Va(pv,pq), Vm(pq)].
% Here s multiplies the base->target increment exactly as CPF setup.

define_constants;
mpcb_i = ext2int(loadcase(mpcb));
mpct_i = ext2int(loadcase(mpct));

baseMVA = mpcb_i.baseMVA;
busb = mpcb_i.bus; genb = mpcb_i.gen; branchb = mpcb_i.branch;
bust = mpct_i.bus; gent = mpct_i.gen;

[ref, pv, pq] = bustypes(busb, genb);
[Ybus, ~, ~] = makeYbus(baseMVA, busb, branchb);

Va0 = pi/180 * busb(:, VA);
Vm0 = busb(:, VM);
npv = numel(pv); npq = numel(pq);

x0 = [Va0([pv; pq]); Vm0(pq); 0.0];
lb = [-2*pi*ones(npv+npq,1); 0.01*ones(npq,1); 0.0];
ub = [ 2*pi*ones(npv+npq,1); 5.00*ones(npq,1); 10.0];

opt = optimoptions('fmincon', ...
    'Algorithm', 'sqp', ...
    'Display', 'off', ...
    'ConstraintTolerance', 1e-8, ...
    'OptimalityTolerance', 1e-7, ...
    'StepTolerance', 1e-9);

if size(busb,1) > 2000
    opt.MaxIterations = 20;
    opt.MaxFunctionEvaluations = 3000;
elseif size(busb,1) > 1000
    opt.MaxIterations = 30;
    opt.MaxFunctionEvaluations = 5000;
elseif size(busb,1) > 300
    opt.MaxIterations = 40;
    opt.MaxFunctionEvaluations = 8000;
else
    opt.MaxIterations = 120;
    opt.MaxFunctionEvaluations = 20000;
end

obj = @(x) -x(end);
nonl = @(x) lu_nlcon(x, Ybus, busb, genb, bust, gent, baseMVA, ref, pv, pq, mpopt);

[x, ~, exitflag, output] = fmincon(obj, x0, [], [], [], [], lb, ub, nonl, opt);

lambda_lu = x(end);
info.exitflag = exitflag;
info.iterations = output.iterations;
info.converged = exitflag > 0;
end

function [c, ceq] = lu_nlcon(x, Ybus, busb, genb, bust, gent, baseMVA, ref, pv, pq, mpopt)
define_constants;
s = x(end);
npv = numel(pv); npq = numel(pq);

Va = pi/180 * busb(:, VA);
Vm = busb(:, VM);
Va([pv; pq]) = x(1:npv+npq);
Vm(pq) = x(npv+npq+1:npv+2*npq);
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

function s = inner_solve_theta(theta, lambda0)
n = [cos(theta); sin(theta)];
[ok, z, ~] = solve_direct_ray(lambda0, n);
s = 1e6;
if ok
    sc = z(5);
    if sc > 0 && isfinite(sc)
        s = sc;
    end
end
end

function [ok, z, info] = solve_direct_ray(lambda0, n)
% Variables z = [alpha; V; w1; w2; s]
z_pool = [
    0.10  1.00  1.00  0.00  0.40
   -0.20  0.90  1.00  0.00  0.50
   -0.35  0.80  1.00  0.00  0.60
   -0.45  0.70  1.00  0.00  0.70
    0.20  1.20  1.00  0.00  0.30]';

max_iter = 100;
tol = 1e-11;
best_s = inf;
best = [];
best_info = struct('iters',0,'converged',false,'residual_inf',inf,'residual_history',[]);

for m = 1:size(z_pool,2)
    z = z_pool(:,m);
    res_hist = zeros(max_iter, 1);
    ok_i = false;

    for k = 1:max_iter
        [F, J] = FJ(z, lambda0, n);
        nr = norm(F, inf);
        res_hist(k) = nr;
        if nr < tol
            ok_i = true;
            break;
        end

        dz = -J \ F;

        alpha_ls = 1.0;
        accepted = false;
        for j = 1:20
            z_try = z + alpha_ls * dz;
            [F_try, ~] = FJ(z_try, lambda0, n);
            if norm(F_try, inf) <= (1 - 1e-4 * alpha_ls) * nr
                z = z_try;
                accepted = true;
                break;
            end
            alpha_ls = 0.5 * alpha_ls;
        end

        if ~accepted
            z = z + 1e-2 * dz;
        end
    end

    if ok_i && z(5) > 0 && isfinite(z(5)) && z(5) < best_s
        best_s = z(5);
        best = z;
        best_info.iters = k;
        best_info.converged = true;
        best_info.residual_inf = res_hist(max(1, k));
        best_info.residual_history = res_hist(1:k);
    end
end

if isempty(best)
    ok = false;
    z = [nan; nan; nan; nan; 1e6];
    info = best_info;
    % Penalize non-converged output in outer loop.
    info.residual_inf = 1e6;
else
    ok = true;
    z = best;
    info = best_info;
end
end

function [F, J] = FJ(z, lambda0, n)
a = z(1);
V = z(2);
w1 = z(3);
w2 = z(4);
s = z(5);

P = lambda0(1) + s * n(1);
Q = lambda0(2) + s * n(2);

f1 = -4 * V * sin(a) - P;
f2 = -4 * V^2 + 4 * V * cos(a) - Q;

J11 = -4 * V * cos(a);
J12 = -4 * sin(a);
J21 = -4 * V * sin(a);
J22 = -8 * V + 4 * cos(a);

% Direct KKT-style system: [f; J^T*w; e1^T*w-1] = 0
F3 = J11 * w1 + J21 * w2;
F4 = J12 * w1 + J22 * w2;
F5 = w1 - 1;

F = [f1; f2; F3; F4; F5];

J = zeros(5, 5);

% dF1
J(1,1) = J11;
J(1,2) = J12;
J(1,5) = -n(1);

% dF2
J(2,1) = J21;
J(2,2) = J22;
J(2,5) = -n(2);

% dF3 = d(J11*w1 + J21*w2)
J(3,1) = (4 * V * sin(a)) * w1 + (-4 * V * cos(a)) * w2;
J(3,2) = (-4 * cos(a)) * w1 + (-4 * sin(a)) * w2;
J(3,3) = J11;
J(3,4) = J21;

% dF4 = d(J12*w1 + J22*w2)
J(4,1) = (-4 * cos(a)) * w1 + (-4 * sin(a)) * w2;
J(4,2) = -8 * w2;
J(4,3) = J12;
J(4,4) = J22;

% dF5
J(5,3) = 1;
end
