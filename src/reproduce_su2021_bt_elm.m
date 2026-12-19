function out = reproduce_su2021_bt_elm(varargin)
%REPRODUCE_SU2021_BT_ELM  Reproduce BT-ELM probabilistic VSM prediction.
%
% This script follows:
%   H.-Y. Su and H.-H. Hong, "An Intelligent Data-Driven Learning Approach to
%   Enhance Online Probabilistic Voltage Stability Margin Prediction," IEEE
%   TPWRS Letters, 2021.
%
% The original paper uses NREL-118 and Taiwan Power System databases generated
% in PSAT. Those data are not included in this workspace. This script recreates
% the method on MATPOWER CPF-generated labels: operating-point perturbations,
% CPF VSM labels, ELM regression, Box-Cox transformation, prediction intervals,
% and online recursive least-squares updates.

cfg = parse_su_args(varargin{:});
cpf_root = fileparts(fileparts(mfilename('fullpath')));
if isempty(cpf_root), cpf_root = pwd; end
cd(cpf_root);
ensure_matpower_su(cfg.MatpowerPath);
rng(cfg.Seed, 'twister');

fprintf('\n=== Su & Hong 2021 BT-ELM reproduction benchmark ===\n');
fprintf('Case=%s, samples=%d, train=%.0f%%, hidden=%d, PI=[%.2f %.2f]\n', ...
    cfg.CaseName, cfg.NumSamples, cfg.TrainRatio * 100, cfg.HiddenNeurons, cfg.AlphaList);

data = generate_vsm_database(cfg);
[train_idx, test_idx] = split_indices(cfg.NumSamples, cfg.TrainRatio, cfg.Seed);
Xtr = data.X(train_idx, :);
ytr = data.y(train_idx);
Xte = data.X(test_idx, :);
yte = data.y(test_idx);

models = struct();
models.ELM = train_elm_model(Xtr, ytr, cfg.HiddenNeurons, cfg.Seed, false, cfg.ElmRidge);
models.BTELM = train_bt_elm_model(Xtr, ytr, cfg.HiddenNeurons, cfg.Seed, cfg);
models.SVR = train_builtin_regressor('SVR', Xtr, ytr);
models.DT = train_builtin_regressor('DT', Xtr, ytr);
models.RF = train_builtin_regressor('RF', Xtr, ytr);
models.ANN = train_builtin_regressor('ANN', Xtr, ytr);

names = fieldnames(models);
det = repmat(struct('name', '', 'rmse', nan, 'mae', nan, 'r2', nan), numel(names), 1);
for i = 1:numel(names)
    yp = predict_model(models.(names{i}), Xte);
    det(i).name = names{i};
    det(i).rmse = sqrt(mean((yp - yte).^2));
    det(i).mae = mean(abs(yp - yte));
    det(i).r2 = 1 - sum((yp - yte).^2) / max(eps, sum((yte - mean(yte)).^2));
end

pi_rows = evaluate_prediction_intervals(models.BTELM, Xtr, ytr, Xte, yte, cfg);
online = run_online_update_demo(models.BTELM, Xte, yte, cfg);

out = struct();
out.config = cfg;
out.data = data;
out.train_idx = train_idx;
out.test_idx = test_idx;
out.deterministic = det;
out.prediction_intervals = pi_rows;
out.online = online;
out.bt_lambda = models.BTELM.lambda;
out.bt_sigma2 = models.BTELM.sigma2;
out.note = ['Original NREL-118/TPS PSAT databases are unavailable; CPF labels ', ...
    'are generated locally from MATPOWER with fixed random seed.'];

save(fullfile('data', 'su2021_bt_elm_reproduction.mat'), 'out', '-v7');
write_su_reproduction_tables(out, cfg);
write_su_reproduction_figure(models.BTELM, Xte, yte, cfg);
assert_su_reproduction_consistency(out, cfg);
fprintf('Saved: su2021_bt_elm_reproduction.mat and validation_tables/table_su2021_reproduction.tex\n');
end

function cfg = parse_su_args(varargin)
cfg = struct();
cfg.MatpowerPath = '';
cfg.CaseName = 'case118';
cfg.NumSamples = 220;
cfg.TrainRatio = 0.70;
cfg.HiddenNeurons = 80;
cfg.Seed = 20260531;
cfg.AlphaList = [0.10, 0.05];
cfg.WindowSize = 100;
cfg.OnlineUpdates = 30;
cfg.ElmRidge = 1e-3;
cfg.ResponseClipMargin = 1.0;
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

function data = generate_vsm_database(cfg)
define_constants;
mpc0 = loadcase(cfg.CaseName);
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
n = cfg.NumSamples;
X = [];
y = nan(n, 1);
meta = repmat(struct('load_scale', nan, 'q_scale', nan, 'direction_mix', nan, ...
    'contingency_branch', 0), n, 1);
fprintf('Generating CPF-labeled VSM database ');
for k = 1:n
    ok = false;
    tries = 0;
    while ~ok && tries < 20
        tries = tries + 1;
        load_scale = 0.80 + 0.40 * rand();
        q_scale = 0.90 + 0.20 * rand();
        direction_mix = rand();
        cont_branch = 0;
        if rand() < 0.20 && size(mpc0.branch, 1) > 10
            cont_branch = randi(size(mpc0.branch, 1));
        end
        [mpcb, mpct] = make_su_sample_cases(mpc0, load_scale, q_scale, direction_mix, cont_branch);
        try
            feat = voltage_phasor_features(mpcb, mpopt);
            lam = cpf_vsm_label_su(mpcb, mpct, mpopt);
            if isfinite(lam) && lam > 0
                ok = true;
                X(k, :) = feat; %#ok<AGROW>
                y(k) = lam;
                meta(k).load_scale = load_scale;
                meta(k).q_scale = q_scale;
                meta(k).direction_mix = direction_mix;
                meta(k).contingency_branch = cont_branch;
            end
        catch
        end
    end
    if ~ok
        error('Failed to generate sample %d after %d attempts.', k, tries);
    end
    if mod(k, max(1, floor(n / 10))) == 0
        fprintf('.');
    end
end
fprintf(' done.\n');
data.X = X;
data.y = y;
data.meta = meta;
data.case_name = cfg.CaseName;
end

function [mpcb, mpct] = make_su_sample_cases(mpc0, load_scale, q_scale, direction_mix, cont_branch)
define_constants;
mpcb = mpc0;
mpcb.bus(:, PD) = load_scale * mpcb.bus(:, PD);
mpcb.bus(:, QD) = load_scale * q_scale * mpcb.bus(:, QD);
if cont_branch > 0
    mpcb.branch(cont_branch, BR_STATUS) = 0;
end
mpct = mpcb;
pd = max(mpcb.bus(:, PD), 0);
qd = max(mpcb.bus(:, QD), 0);
rand_dir = rand(size(pd));
rand_dir = rand_dir / max(mean(rand_dir(pd > 0)), eps);
dir = direction_mix * ones(size(pd)) + (1 - direction_mix) * rand_dir;
mpct.bus(:, PD) = mpcb.bus(:, PD) + 0.75 * pd .* dir;
mpct.bus(:, QD) = mpcb.bus(:, QD) + 0.75 * qd .* dir;
on = mpcb.gen(:, GEN_STATUS) > 0;
mpct.gen(on, PG) = mpcb.gen(on, PG) + sum(mpct.bus(:, PD) - mpcb.bus(:, PD)) / max(1, nnz(on));
end

function feat = voltage_phasor_features(mpc, mpopt)
define_constants;
res = runpf(mpc, mpopt);
if ~res.success
    error('PF failed.');
end
pq = find(res.bus(:, BUS_TYPE) == PQ);
Vmag = res.bus(pq, VM);
Vang = res.bus(pq, VA) / 180 * pi;
feat = [Vmag(:); Vang(:)].';
end

function lam = cpf_vsm_label_su(mpcb, mpct, mpopt)
mpopt_cpf = mpoption(mpopt, 'cpf.stop_at', 'NOSE', 'cpf.step', 0.04, ...
    'cpf.adapt_step', 1, 'cpf.step_max', 0.15);
res = runcpf(mpcb, mpct, mpopt_cpf);
lam = res.cpf.lam(end);
end

function [train_idx, test_idx] = split_indices(n, ratio, seed)
rng(seed, 'twister');
idx = randperm(n);
ntr = round(ratio * n);
train_idx = idx(1:ntr);
test_idx = idx(ntr + 1:end);
end

function mdl = train_elm_model(X, y, hidden, seed, transformed, ridge)
rng(seed, 'twister');
[Xn, mu, sig] = zscore_train(X);
input_dim = size(Xn, 2);
W = randn(input_dim, hidden);
b = randn(1, hidden);
G = elm_hidden(Xn, W, b);
beta = solve_ridge(G, y, ridge);
mdl = struct('type', 'ELM', 'W', W, 'b', b, 'beta', beta, ...
    'mu', mu, 'sig', sig, 'transformed', transformed);
end

function mdl = train_bt_elm_model(X, y, hidden, seed, cfg)
[Xn, mu, sig] = zscore_train(X);
rng(seed, 'twister');
W = randn(size(Xn, 2), hidden);
b = randn(1, hidden);
G = elm_hidden(Xn, W, b);
lambda_grid = -0.5:0.05:1.5;
best_ll = -inf;
best = struct();
for lam = lambda_grid
    yt = boxcox_forward(y, lam);
    beta = solve_ridge(G, yt, cfg.ElmRidge);
    yfit = boxcox_inverse_limited(G * beta, lam, y, cfg.ResponseClipMargin);
    if any(~isfinite(yfit))
        continue;
    end
    err = yt - G * beta;
    sig2 = mean(err.^2);
    ll = -numel(y) / 2 * log(max(sig2, eps)) + (lam - 1) * sum(log(max(y, eps)));
    if ll > best_ll
        best_ll = ll;
        best.lambda = lam;
        best.beta = beta;
        best.sigma2 = sig2;
        best.err = err;
    end
end
mdl = struct('type', 'BTELM', 'W', W, 'b', b, 'beta', best.beta, ...
    'mu', mu, 'sig', sig, 'lambda', best.lambda, 'sigma2', best.sigma2, ...
    'train_error_t', best.err, 'Phi', pinv(G.' * G + 1e-8 * eye(size(G, 2))), ...
    'transformed', true, 'y_reference', y, 'clip_margin', cfg.ResponseClipMargin);
end

function mdl = train_builtin_regressor(kind, X, y)
switch kind
    case 'SVR'
        m = fitrsvm(X, y, 'KernelFunction', 'gaussian', 'Standardize', true);
    case 'DT'
        m = fitrtree(X, y, 'MinLeafSize', 5);
    case 'RF'
        m = TreeBagger(80, X, y, 'Method', 'regression', 'MinLeafSize', 5);
    case 'ANN'
        if exist('fitrnet', 'file') == 2
            m = fitrnet(X, y, 'LayerSizes', 20, 'Standardize', true);
        else
            m = fitrensemble(X, y, 'Method', 'LSBoost', 'NumLearningCycles', 60);
        end
    otherwise
        error('Unknown regressor %s.', kind);
end
mdl = struct('type', kind, 'model', m);
end

function yhat = predict_model(mdl, X)
switch mdl.type
    case 'ELM'
        Xn = zscore_apply(X, mdl.mu, mdl.sig);
        yhat = elm_hidden(Xn, mdl.W, mdl.b) * mdl.beta;
    case 'BTELM'
        Xn = zscore_apply(X, mdl.mu, mdl.sig);
        yt = elm_hidden(Xn, mdl.W, mdl.b) * mdl.beta;
        yhat = boxcox_inverse_limited(yt, mdl.lambda, mdl.y_reference, mdl.clip_margin);
    case 'RF'
        yhat = predict(mdl.model, X);
    otherwise
        yhat = predict(mdl.model, X);
end
yhat = yhat(:);
end

function pi_rows = evaluate_prediction_intervals(mdl, Xtr, ytr, Xte, yte, cfg)
[~, yp_t] = predict_bt_elm_transformed(mdl, Xte);
err_t = mdl.train_error_t;
m = min(cfg.WindowSize, numel(err_t));
sig2 = var(err_t(end - m + 1:end), 1);
pi_rows = repmat(struct('alpha', nan, 'nominal', nan, 'picp', nan, ...
    'winkler', nan, 'mean_width', nan), numel(cfg.AlphaList), 1);
for i = 1:numel(cfg.AlphaList)
    alpha = cfg.AlphaList(i);
    z = normal_quantile(1 - alpha / 2);
    lo_t = yp_t - z * sqrt(sig2);
    hi_t = yp_t + z * sqrt(sig2);
    lo = boxcox_inverse_limited(lo_t, mdl.lambda, mdl.y_reference, mdl.clip_margin);
    hi = boxcox_inverse_limited(hi_t, mdl.lambda, mdl.y_reference, mdl.clip_margin);
    bounds = sort([lo(:), hi(:)], 2);
    lo = bounds(:, 1);
    hi = bounds(:, 2);
    inside = yte >= lo & yte <= hi;
    width = hi - lo;
    penalty = (2 / alpha) * ((lo - yte) .* (yte < lo) + (yte - hi) .* (yte > hi));
    pi_rows(i).alpha = alpha;
    pi_rows(i).nominal = 1 - alpha;
    pi_rows(i).picp = mean(inside);
    pi_rows(i).winkler = mean(width + penalty);
    pi_rows(i).mean_width = mean(width);
end
end

function online = run_online_update_demo(mdl, X, y, cfg)
n = min(cfg.OnlineUpdates, size(X, 1));
rmse_before = sqrt(mean((predict_model(mdl, X(1:n, :)) - y(1:n)).^2));
beta = mdl.beta;
Phi = mdl.Phi;
for k = 1:n
    xk = zscore_apply(X(k, :), mdl.mu, mdl.sig);
    g = elm_hidden(xk, mdl.W, mdl.b);
    yt = boxcox_forward(y(k), mdl.lambda);
    den = 1 + g * Phi * g.';
    Phi = Phi - (Phi * g.' * g * Phi) / den;
    beta = beta + Phi * g.' * (yt - g * beta);
end
mdl2 = mdl;
mdl2.beta = beta;
mdl2.Phi = Phi;
rmse_after = sqrt(mean((predict_model(mdl2, X(1:n, :)) - y(1:n)).^2));
online.n_updates = n;
online.rmse_before = rmse_before;
online.rmse_after = rmse_after;
end

function beta = solve_ridge(G, y, ridge)
if nargin < 3 || ridge <= 0
    beta = pinv(G) * y;
else
    beta = (G.' * G + ridge * eye(size(G, 2))) \ (G.' * y);
end
end

function [yhat, yt] = predict_bt_elm_transformed(mdl, X)
Xn = zscore_apply(X, mdl.mu, mdl.sig);
yt = elm_hidden(Xn, mdl.W, mdl.b) * mdl.beta;
yhat = boxcox_inverse_limited(yt, mdl.lambda, mdl.y_reference, mdl.clip_margin);
end

function [Xn, mu, sig] = zscore_train(X)
mu = mean(X, 1);
sig = std(X, 0, 1);
sig(sig < 1e-9) = 1;
Xn = (X - mu) ./ sig;
end

function Xn = zscore_apply(X, mu, sig)
Xn = (X - mu) ./ sig;
end

function G = elm_hidden(X, W, b)
G = 1 ./ (1 + exp(-(X * W + b)));
end

function yt = boxcox_forward(y, lam)
y = max(y, 1e-9);
if abs(lam) < 1e-10
    yt = log(y);
else
    yt = (y .^ lam - 1) / lam;
end
end

function y = boxcox_inverse(yt, lam)
if abs(lam) < 1e-10
    y = exp(yt);
else
    y = max(1 + lam * yt, 1e-12) .^ (1 / lam);
end
end

function y = boxcox_inverse_limited(yt, lam, yref, margin)
ylo = max(1e-8, min(yref));
yhi = max(yref);
yrange = max(yhi - ylo, 1e-6);
ylo = max(1e-8, ylo - margin * yrange);
yhi = yhi + margin * yrange;
tlo = boxcox_forward(ylo, lam);
thi = boxcox_forward(yhi, lam);
yt = min(max(yt, min(tlo, thi)), max(tlo, thi));
y = boxcox_inverse(yt, lam);
end

function z = normal_quantile(p)
z = -sqrt(2) * erfcinv(2 * p);
end

function write_su_reproduction_tables(out, cfg)
if exist(cfg.TableDir, 'dir') ~= 7
    mkdir(cfg.TableDir);
end
fn = fullfile(cfg.TableDir, 'table_su2021_reproduction.tex');
fid = fopen(fn, 'w');
assert(fid > 0, 'Cannot open %s.', fn);
fprintf(fid, '%% Auto-generated by reproduce_su2021_bt_elm.m. Do not edit by hand.\n');
fprintf(fid, '\\begin{table}[H]\n\\centering\n\\scriptsize\n');
fprintf(fid, '\\caption{Su 2021 BT-ELM Reproduction Benchmark on CPF-Generated VSM Labels}\n');
fprintf(fid, '\\label{tab:su2021_reproduction}\n');
fprintf(fid, '\\resizebox{\\columnwidth}{!}{%%\n');
fprintf(fid, '\\begin{tabular}{lrrr}\n\\hline\n');
fprintf(fid, 'Model & RMSE & MAE & $R^2$ \\\\\n\\hline\n');
for i = 1:numel(out.deterministic)
    d = out.deterministic(i);
    fprintf(fid, '%s & %.4f & %.4f & %.4f \\\\\n', d.name, d.rmse, d.mae, d.r2);
end
fprintf(fid, '\\hline\n');
fprintf(fid, '\\multicolumn{4}{l}{\\footnotesize BT-ELM: $\\lambda=%.2f$, ridge %.1e, %d CPF-labeled samples with 70/30 split.}\\\\\n', ...
    out.bt_lambda, cfg.ElmRidge, cfg.NumSamples);
for i = 1:numel(out.prediction_intervals)
    p = out.prediction_intervals(i);
    fprintf(fid, '\\multicolumn{4}{l}{\\footnotesize PI %.0f\\%%: PICP %.3f, Winkler %.3f, mean width %.3f.}\\\\\n', ...
        100 * p.nominal, p.picp, p.winkler, p.mean_width);
end
fprintf(fid, '\\multicolumn{4}{l}{\\footnotesize Online update demo: RMSE %.4f $\\rightarrow$ %.4f over %d updates.}\\\\\n', ...
    out.online.rmse_before, out.online.rmse_after, out.online.n_updates);
fprintf(fid, '\\end{tabular}\n}\n\\end{table}\n');
fclose(fid);
end

function write_su_reproduction_figure(mdl, Xte, yte, cfg)
[yp, yp_t] = predict_bt_elm_transformed(mdl, Xte);
err_t = mdl.train_error_t;
m = min(cfg.WindowSize, numel(err_t));
sig2 = var(err_t(end - m + 1:end), 1);
alpha = min(cfg.AlphaList);
z = normal_quantile(1 - alpha / 2);
lo = boxcox_inverse_limited(yp_t - z * sqrt(sig2), mdl.lambda, mdl.y_reference, mdl.clip_margin);
hi = boxcox_inverse_limited(yp_t + z * sqrt(sig2), mdl.lambda, mdl.y_reference, mdl.clip_margin);
bounds = sort([lo(:), hi(:)], 2);
lo = bounds(:, 1);
hi = bounds(:, 2);
n = min(50, numel(yte));
x = 1:n;
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [100 100 760 360]);
hold on;
fill([x, fliplr(x)], [lo(1:n).', fliplr(hi(1:n).')], [0.82 0.89 0.98], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.9);
plot(x, yte(1:n), 'k-', 'LineWidth', 1.4);
plot(x, yp(1:n), '-', 'Color', [0.10 0.35 0.72], 'LineWidth', 1.4);
grid on;
box on;
xlabel('Test sample');
ylabel('VSM label');
legend({'95% PI', 'CPF label', 'BT-ELM mean'}, 'Location', 'best');
title('Su 2021 BT-ELM Reproduction on Local CPF Labels');
exportgraphics(fig, fullfile('figures', 'fig_su2021_bt_elm_reproduction.pdf'), 'ContentType', 'vector');
close(fig);
end

function assert_su_reproduction_consistency(out, cfg)
fn = fullfile(cfg.TableDir, 'table_su2021_reproduction.tex');
txt = fileread(fn);
for i = 1:numel(out.deterministic)
    d = out.deterministic(i);
    assert(contains(txt, sprintf('%.4f', d.rmse)), ...
        'Su reproduction table RMSE mismatch for %s.', d.name);
    assert(contains(txt, sprintf('%.4f', d.r2)), ...
        'Su reproduction table R2 mismatch for %s.', d.name);
end
for i = 1:numel(out.prediction_intervals)
    p = out.prediction_intervals(i);
    assert(contains(txt, sprintf('PICP %.3f', p.picp)), ...
        'Su reproduction table PICP mismatch.');
end
assert(exist(fullfile('figures', 'fig_su2021_bt_elm_reproduction.pdf'), 'file') == 2, ...
    'Su reproduction figure was not generated.');
end

function ensure_matpower_su(user_path)
if ~isempty(user_path)
    addpath(genpath(user_path));
end
if exist('runcpf', 'file') == 2 && exist('runpf', 'file') == 2
    return;
end
candidates = {fullfile(fileparts(mfilename('fullpath')), '..', '..', 'matpower'), ...
              fullfile(getenv('HOME'), 'Codes', 'matpower')};
for i = 1:numel(candidates)
    if exist(candidates{i}, 'dir') == 7
        addpath(genpath(candidates{i}));
    end
end
if exist('runcpf', 'file') ~= 2
    error('MATPOWER not found. Use reproduce_su2021_bt_elm(''MatpowerPath'', path).');
end
end
