function out = reproduce_song2024_vsc_opf(varargin)
%REPRODUCE_SONG2024_VSC_OPF  Reproduce the core Song et al. VSC-OPF benchmark.
%
% This script follows the reproducible parts of:
%   Y. Song, T. Liu, and Y. Hou, "Voltage Stability Constrained Optimal
%   Power Flow Considering PV-PQ Bus Type Switching: Formulation and
%   Convexification," IEEE TPWRS, 2024.
%
% The paper's full numerical OPF uses CVX + MOSEK to solve an SDP relaxation
% with outer linearization. CVX/MOSEK are not available in this workspace, so
% this script reproduces the core benchmark mechanisms with local tools:
%   1) IEEE-118 heavy-load setup from the paper;
%   2) normal AC OPF solution S1 with MATPOWER;
%   3) PV-PQ bus-type identification from reactive limits;
%   4) actual variable-size Jacobian J_pf and constant-size Jacobian J_M;
%   5) optional nonlinear fmincon VSC-OPF surrogates for fixed and smooth
%      bus-type indicators.

cfg = parse_song_args(varargin{:});
cpf_root = fileparts(fileparts(mfilename('fullpath')));
if isempty(cpf_root), cpf_root = pwd; end
cd(cpf_root);
ensure_matpower_song(cfg.MatpowerPath);
rng(cfg.Seed, 'twister');

define_constants;
mpopt = mpoption('out.all', 0, 'verbose', 0);
mpc0 = loadcase('case118');
mpc = make_song_heavy_case(mpc0, cfg);

out = struct();
out.config = cfg;
out.environment.cvx_available = exist('cvx_begin', 'file') == 2;
out.environment.mosek_available = exist('mosekopt', 'file') == 2;
out.environment.note = ['Full SDP outer-linearization reproduction requires CVX/MOSEK. ', ...
    'This script reproduces the paper core with MATPOWER/fmincon.'];

fprintf('\n=== Song 2024 VSC-OPF reproduction benchmark ===\n');
fprintf('CVX available: %d, MOSEK available: %d\n', out.environment.cvx_available, out.environment.mosek_available);
fprintf('Case: IEEE-118 heavy load, lambda_vsm=%.3f, M=%.1e, 2p=%d\n', ...
    cfg.LambdaVsm, cfg.BigM, cfg.SmoothingExponent);

t0 = tic;
res_s1 = runopf(mpc, mpopt);
out.S1.time = toc(t0);
out.S1.success = logical(res_s1.success);
assert(out.S1.success, 'Normal OPF S1 did not converge.');
out.S1.cost = res_s1.f;
out.S1.eval = evaluate_song_solution(mpc, res_s1.bus, res_s1.gen, ...
    'actual', [], cfg);
out.S1.name = 'S1 normal OPF';
fprintf('S1 normal OPF: cost=%.3f, minreal(Jpf)=%.4f, minreal(JM)=%.4f, PV=%d, PQ-limited=%d\n', ...
    out.S1.cost, out.S1.eval.min_real_Jpf, out.S1.eval.min_real_JM, ...
    out.S1.eval.n_pv_functional, out.S1.eval.n_pq_limited_gen);

fixed_profile = out.S1.eval.gen_is_functional_pv;

if cfg.RunFmincon
    out.S2 = solve_song_vsc_fmincon(mpc, res_s1, fixed_profile, 'fixed', cfg);
    out.S3 = solve_song_vsc_fmincon(mpc, res_s1, fixed_profile, 'smooth', cfg);
else
    out.S2 = evaluate_fixed_profile_only(mpc, res_s1, fixed_profile, cfg);
    out.S3 = evaluate_smooth_profile_only(mpc, res_s1, cfg);
end

out.summary = summarize_song_reproduction(out);
save(fullfile('data', 'song2024_vsc_opf_reproduction.mat'), 'out', '-v7');
write_song_reproduction_table(out, cfg);
assert_song_reproduction_consistency(out, cfg);
fprintf('Saved: song2024_vsc_opf_reproduction.mat and validation_tables/table_song2024_reproduction.tex\n');
end

function cfg = parse_song_args(varargin)
cfg = struct();
cfg.MatpowerPath = '';
cfg.Seed = 20260531;
cfg.RunFmincon = true;
cfg.MaxIterations = 80;
cfg.MaxFunctionEvaluations = 40000;
cfg.LoadScale = 1.30;
cfg.PmaxScale = 1.30;
cfg.BranchRateA = 330;
cfg.Vmin = 0.94;
cfg.Vmax = 1.06;
cfg.LambdaVsm = 0.20;
cfg.BigM = 1e3;
cfg.SmoothingExponent = 6;
cfg.QThreshold = 0.02;
cfg.TableDir = 'validation_tables';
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

function mpc = make_song_heavy_case(mpc0, cfg)
define_constants;
mpc = mpc0;
mpc.bus(:, PD) = cfg.LoadScale * mpc.bus(:, PD);
mpc.bus(:, QD) = cfg.LoadScale * mpc.bus(:, QD);
mpc.bus(:, VMIN) = cfg.Vmin;
mpc.bus(:, VMAX) = cfg.Vmax;
mpc.gen(:, PMAX) = cfg.PmaxScale * mpc.gen(:, PMAX);
mpc.branch(:, RATE_A) = cfg.BranchRateA;
mpc.branch(:, RATE_B) = cfg.BranchRateA;
mpc.branch(:, RATE_C) = cfg.BranchRateA;
end

function sol = solve_song_vsc_fmincon(mpc, res0, fixed_profile, mode, cfg)
define_constants;
nb = size(mpc.bus, 1);
ng = size(mpc.gen, 1);
ref = find(mpc.bus(:, BUS_TYPE) == REF);
nonref = setdiff((1:nb).', ref);

z0 = pack_song_z(res0.bus, res0.gen, nonref);
lb = [-pi * ones(numel(nonref), 1);
      mpc.bus(:, VMIN);
      mpc.gen(:, PMIN);
      mpc.gen(:, QMIN)];
ub = [ pi * ones(numel(nonref), 1);
      mpc.bus(:, VMAX);
      mpc.gen(:, PMAX);
      mpc.gen(:, QMAX)];

obj = @(z) song_cost(mpc, z, nonref, nb, ng);
nonl = @(z) song_vsc_constraints(mpc, z, nonref, fixed_profile, mode, cfg);
opt = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
    'MaxIterations', cfg.MaxIterations, ...
    'MaxFunctionEvaluations', cfg.MaxFunctionEvaluations, ...
    'ConstraintTolerance', 1e-6, 'OptimalityTolerance', 1e-5, ...
    'StepTolerance', 1e-8);

fprintf('Solving %s VSC-OPF surrogate with fmincon ... ', mode);
t0 = tic;
[z, fval, exitflag, output] = fmincon(obj, z0, [], [], [], [], lb, ub, nonl, opt);
elapsed = toc(t0);
[bus, gen] = unpack_song_z(mpc, z, nonref, nb, ng);
eval_mode = mode;
if strcmp(mode, 'fixed')
    eval_profile = fixed_profile;
else
    eval_profile = [];
end
ev = evaluate_song_solution(mpc, bus, gen, eval_mode, eval_profile, cfg);

sol = struct();
sol.name = ['VSC-OPF surrogate ' mode];
sol.mode = mode;
sol.success = exitflag > 0;
sol.exitflag = exitflag;
sol.output = output;
sol.cost = fval;
sol.time = elapsed;
sol.bus = bus;
sol.gen = gen;
sol.eval = ev;
fprintf('cost=%.3f, minreal(JM)=%.4f, minreal(Jpf)=%.4f, exit=%d\n', ...
    fval, ev.min_real_JM, ev.min_real_Jpf, exitflag);
end

function sol = evaluate_fixed_profile_only(mpc, res0, fixed_profile, cfg)
sol.name = 'S2 fixed-profile evaluation only';
sol.mode = 'fixed';
sol.success = true;
sol.exitflag = NaN;
sol.output = struct();
sol.cost = res0.f;
sol.time = 0;
sol.bus = res0.bus;
sol.gen = res0.gen;
sol.eval = evaluate_song_solution(mpc, res0.bus, res0.gen, 'fixed', fixed_profile, cfg);
end

function sol = evaluate_smooth_profile_only(mpc, res0, cfg)
sol.name = 'S3 smooth-profile evaluation only';
sol.mode = 'smooth';
sol.success = true;
sol.exitflag = NaN;
sol.output = struct();
sol.cost = res0.f;
sol.time = 0;
sol.bus = res0.bus;
sol.gen = res0.gen;
sol.eval = evaluate_song_solution(mpc, res0.bus, res0.gen, 'smooth', [], cfg);
end

function z = pack_song_z(bus, gen, nonref)
define_constants;
z = [pi/180 * bus(nonref, VA);
     bus(:, VM);
     gen(:, PG);
     gen(:, QG)];
end

function [bus, gen] = unpack_song_z(mpc, z, nonref, nb, ng)
define_constants;
bus = mpc.bus;
gen = mpc.gen;
na = numel(nonref);
Va = pi / 180 * bus(:, VA);
Va(nonref) = z(1:na);
Vm = z(na + (1:nb));
Pg = z(na + nb + (1:ng));
Qg = z(na + nb + ng + (1:ng));
bus(:, VA) = 180 / pi * Va;
bus(:, VM) = Vm;
gen(:, PG) = Pg;
gen(:, QG) = Qg;
end

function f = song_cost(mpc, z, nonref, nb, ng)
define_constants;
Pg = z(numel(nonref) + nb + (1:ng));
f = sum(totcost(mpc.gencost, Pg));
end

function [c, ceq] = song_vsc_constraints(mpc, z, nonref, fixed_profile, mode, cfg)
define_constants;
nb = size(mpc.bus, 1);
ng = size(mpc.gen, 1);
[bus, gen] = unpack_song_z(mpc, z, nonref, nb, ng);
[Ybus, ~, ~] = makeYbus(mpc.baseMVA, bus, mpc.branch);
V = bus(:, VM) .* exp(1j * pi/180 * bus(:, VA));
Sinj = V .* conj(Ybus * V) * mpc.baseMVA;
Pg_bus = accumarray(gen(:, GEN_BUS), gen(:, PG) .* (gen(:, GEN_STATUS) > 0), [nb, 1]);
Qg_bus = accumarray(gen(:, GEN_BUS), gen(:, QG) .* (gen(:, GEN_STATUS) > 0), [nb, 1]);
ceq = [(real(Sinj) - Pg_bus + bus(:, PD)) / mpc.baseMVA;
       (imag(Sinj) - Qg_bus + bus(:, QD)) / mpc.baseMVA];
ev = evaluate_song_solution(mpc, bus, gen, mode, fixed_profile, cfg);
c = cfg.LambdaVsm - ev.min_real_JM;
end

function ev = evaluate_song_solution(mpc, bus, gen, mode, fixed_profile, cfg)
define_constants;
nb = size(bus, 1);
ref = find(bus(:, BUS_TYPE) == REF);
nonref = setdiff((1:nb).', ref);
[Ybus, ~, ~] = makeYbus(mpc.baseMVA, bus, mpc.branch);
V = bus(:, VM) .* exp(1j * pi/180 * bus(:, VA));
[dSbus_dVa, dSbus_dVm] = dSbus_dV(Ybus, V);
scale = sparse(1:numel(nonref), 1:numel(nonref), abs(V(nonref)), numel(nonref), numel(nonref));
H = real(dSbus_dVa(nonref, nonref));
N = real(dSbus_dVm(nonref, nonref)) * scale;
K = imag(dSbus_dVa(nonref, nonref));
L = imag(dSbus_dVm(nonref, nonref)) * scale;

[gen_bus, qg_bus, qmin_bus, qmax_bus] = aggregate_gen_q(gen, nb);
[gen_is_pv, gen_is_pq_limited] = identify_functional_pv(gen_bus, qg_bus, qmin_bus, qmax_bus, cfg);
pq_actual = unique([find(bus(:, BUS_TYPE) == PQ); gen_bus(gen_is_pq_limited)]);
pq_actual = setdiff(pq_actual(:), ref);
if isempty(pq_actual)
    pq_actual = find(bus(:, BUS_TYPE) == PQ);
end
Jpf = [H, real(dSbus_dVm(nonref, pq_actual)) * sparse(1:numel(pq_actual), 1:numel(pq_actual), abs(V(pq_actual)), numel(pq_actual), numel(pq_actual));
       imag(dSbus_dVa(pq_actual, nonref)), imag(dSbus_dVm(pq_actual, pq_actual)) * sparse(1:numel(pq_actual), 1:numel(pq_actual), abs(V(pq_actual)), numel(pq_actual), numel(pq_actual))];

m = zeros(nb, 1);
switch lower(mode)
    case 'fixed'
        assert(~isempty(fixed_profile), 'Fixed mode requires fixed_profile.');
        m(gen_bus(fixed_profile)) = cfg.BigM;
    case 'smooth'
        m = smooth_bus_indicator(gen_bus, qg_bus, qmin_bus, qmax_bus, cfg, nb);
    otherwise
        m(gen_bus(gen_is_pv)) = cfg.BigM;
end
L_M = L;
for k = 1:numel(nonref)
    b = nonref(k);
    L_M(k, k) = L_M(k, k) + m(b);
end
JM = [H, N; K, L_M];

ev = struct();
ev.min_real_Jpf = min(real(eig(full(Jpf))));
ev.min_real_JM = min(real(eig(full(JM))));
ev.n_pv_functional = nnz(gen_is_pv);
ev.n_pq_limited_gen = nnz(gen_is_pq_limited);
ev.gen_bus = gen_bus;
ev.gen_is_functional_pv = gen_is_pv;
ev.gen_is_pq_limited = gen_is_pq_limited;
ev.m_indicator = m(gen_bus);
ev.pq_actual = pq_actual;
end

function [gen_bus, qg_bus, qmin_bus, qmax_bus] = aggregate_gen_q(gen, nb)
define_constants;
on = gen(:, GEN_STATUS) > 0;
gen_bus = unique(gen(on, GEN_BUS), 'stable');
qg_bus = accumarray(gen(on, GEN_BUS), gen(on, QG), [nb, 1]);
qmin_bus = accumarray(gen(on, GEN_BUS), gen(on, QMIN), [nb, 1]);
qmax_bus = accumarray(gen(on, GEN_BUS), gen(on, QMAX), [nb, 1]);
end

function [is_pv, is_pq_limited] = identify_functional_pv(gen_bus, qg_bus, qmin_bus, qmax_bus, cfg)
span = max(qmax_bus(gen_bus) - qmin_bus(gen_bus), 1e-6);
near_max = qmax_bus(gen_bus) - qg_bus(gen_bus) <= cfg.QThreshold * span;
near_min = qg_bus(gen_bus) - qmin_bus(gen_bus) <= cfg.QThreshold * span;
is_pq_limited = near_max | near_min;
is_pv = ~is_pq_limited;
end

function m = smooth_bus_indicator(gen_bus, qg_bus, qmin_bus, qmax_bus, cfg, nb)
m = zeros(nb, 1);
for ii = 1:numel(gen_bus)
    b = gen_bus(ii);
    den = 0.5 * (qmax_bus(b) - qmin_bus(b));
    if den <= 1e-9
        m(b) = 0;
        continue;
    end
    mid = 0.5 * (qmax_bus(b) + qmin_bus(b));
    xi = (qg_bus(b) - mid) / den;
    val = 1 - min(abs(xi), 1) ^ cfg.SmoothingExponent;
    m(b) = cfg.BigM * sqrt(max(0, val));
end
end

function s = summarize_song_reproduction(out)
s = struct();
s.cvx_available = out.environment.cvx_available;
s.mosek_available = out.environment.mosek_available;
s.S1_cost = out.S1.cost;
s.S1_min_real_Jpf = out.S1.eval.min_real_Jpf;
s.S1_min_real_JM = out.S1.eval.min_real_JM;
s.S2_cost = out.S2.cost;
s.S2_min_real_Jpf = out.S2.eval.min_real_Jpf;
s.S2_min_real_JM = out.S2.eval.min_real_JM;
s.S3_cost = out.S3.cost;
s.S3_min_real_Jpf = out.S3.eval.min_real_Jpf;
s.S3_min_real_JM = out.S3.eval.min_real_JM;
s.S2_cost_increase_pct = (out.S2.cost / out.S1.cost - 1) * 100;
s.S3_cost_increase_pct = (out.S3.cost / out.S1.cost - 1) * 100;
end

function write_song_reproduction_table(out, cfg)
if exist(cfg.TableDir, 'dir') ~= 7
    mkdir(cfg.TableDir);
end
fn = fullfile(cfg.TableDir, 'table_song2024_reproduction.tex');
fid = fopen(fn, 'w');
assert(fid > 0, 'Cannot open %s.', fn);
fprintf(fid, '%% Auto-generated by reproduce_song2024_vsc_opf.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n\\centering\n\\scriptsize\n');
fprintf(fid, '\\caption{Song 2024 VSC-OPF Reproduction Benchmark on IEEE-118}\n');
fprintf(fid, '\\label{tab:song2024_reproduction}\n');
fprintf(fid, '\\resizebox{\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrrrrl}\n\\hline\n');
fprintf(fid, 'Case & Cost & $\\Re\\{\\lambda_{\\min}(J_{pf})\\}$ & $\\Re\\{\\lambda_{\\min}(J_M)\\}$ & PV gen & PQ-limited gen & Status \\\\\n');
fprintf(fid, '\\hline\n');
write_song_row(fid, 'S1 normal OPF', out.S1);
write_song_row(fid, 'S2 fixed type', out.S2);
write_song_row(fid, 'S3 smooth type', out.S3);
fprintf(fid, '\\hline\n');
fprintf(fid, '\\multicolumn{7}{l}{\\footnotesize CVX/MOSEK available: %d/%d; local MATPOWER/fmincon surrogate, not the original SDP outer-linearization solve.}\\\\\n', ...
    out.environment.cvx_available, out.environment.mosek_available);
fprintf(fid, '\\end{tabular}\n}\n\\end{table}\n');
fclose(fid);
end

function write_song_row(fid, label, s)
status = song_status_text(s);
fprintf(fid, '%s & %.2f & %.4f & %.4f & %d & %d & %s \\\\\n', label, s.cost, ...
    s.eval.min_real_Jpf, s.eval.min_real_JM, s.eval.n_pv_functional, s.eval.n_pq_limited_gen, status);
end

function status = song_status_text(s)
if ~isfield(s, 'exitflag') || isnan(s.exitflag)
    status = 'OPF ok';
elseif s.success
    status = sprintf('fmincon %d', s.exitflag);
else
    status = sprintf('diagnostic %d', s.exitflag);
end
end

function assert_song_reproduction_consistency(out, cfg)
fn = fullfile(cfg.TableDir, 'table_song2024_reproduction.tex');
txt = fileread(fn);
rows = {out.S1, out.S2, out.S3};
for i = 1:numel(rows)
    s = rows{i};
    assert(contains(txt, sprintf('%.2f', s.cost)), ...
        'Song reproduction table cost mismatch.');
    assert(contains(txt, sprintf('%.4f', s.eval.min_real_Jpf)), ...
        'Song reproduction table Jpf mismatch.');
    assert(contains(txt, sprintf('%.4f', s.eval.min_real_JM)), ...
        'Song reproduction table JM mismatch.');
end
assert(contains(txt, sprintf('CVX/MOSEK available: %d/%d', ...
    out.environment.cvx_available, out.environment.mosek_available)), ...
    'Song reproduction table environment mismatch.');
end

function ensure_matpower_song(user_path)
if ~isempty(user_path)
    addpath(genpath(user_path));
end
if exist('runopf', 'file') == 2 && exist('makeYbus', 'file') == 2
    return;
end
candidates = {fullfile(fileparts(mfilename('fullpath')), '..', '..', 'matpower'), ...
              fullfile(getenv('HOME'), 'Codes', 'matpower')};
for i = 1:numel(candidates)
    if exist(candidates{i}, 'dir') == 7
        addpath(genpath(candidates{i}));
    end
end
if exist('runopf', 'file') ~= 2
    error('MATPOWER not found. Use reproduce_song2024_vsc_opf(''MatpowerPath'', path).');
end
end
