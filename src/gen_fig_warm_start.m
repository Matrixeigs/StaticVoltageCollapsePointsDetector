%% gen_fig_warm_start.m
%  Nash-support-guided warm-start trace on IEEE-30.
cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
if exist('mpoption', 'file') ~= 2 || exist('newtonpf', 'file') ~= 2
    local_mp = fullfile(cpf_root, '..', 'matpower');
    if exist(local_mp, 'dir') == 7
        addpath(genpath(local_mp));
    end
end
assert(exist('mpoption', 'file') == 2 && exist('newtonpf', 'file') == 2, ...
    'MATPOWER is not on the MATLAB path. Prefer run_all_validation(''MatpowerPath'', ...).');

define_constants;
mpopt = mpoption('out.all', 0, 'verbose', 0, 'pf.enforce_q_lims', 0);
mpcb_ext = loadcase('case30');
mpct_ext = make_target_case_local(mpcb_ext);

opts = struct('tol', 1e-10, 'max_iter', 50, 'verbose', 0, ...
    'lambda0', 1.0, 'store_iterates', true, 'enable_modern', false, ...
    'warm_start_mode', 'nash_support', ...
    'nash_kkt_tol', 5e-3, 'nash_bracket_tol', 5e-3, ...
    'nash_min_bisect', 2, 'nash_max_bisect', 12, ...
    'nash_early_stop', true);
[lam_star, V_star, info] = direct_nose_point(mpcb_ext, mpct_ext, mpopt, opts);
wi = info.warm_start;

lam_seq = [wi.ramp_lam(:); wi.bisect_lam(wi.bisect_ok == 1)];
crit_seq = [wi.ramp_crit(:); wi.bisect_crit(wi.bisect_ok == 1)];
valid = isfinite(lam_seq) & isfinite(crit_seq) & crit_seq > 0;
lam_seq = lam_seq(valid);
crit_seq = crit_seq(valid);

seed_lam = info.lambda_seed;
seed_crit = wi.nash_crit_seed;
nose_vm = min(abs(V_star));

FN = 'Times New Roman'; FS = 8.0; TFS = 8.6; LW = 1.4; MS = 5.5;
C_pf = [0 0.35 0.70];
C_nash = [0.80 0.15 0.10];
C_seed = [0.13 0.55 0.13];
C_newt = [0.45 0.20 0.65];

fig = figure('Units', 'centimeters', 'Position', [2 2 13.6 7.6], 'Color', 'white');
set(fig, 'Toolbar', 'none');
ax1 = axes(fig); ax1.Toolbar.Visible = 'off'; hold(ax1, 'on');
set(ax1, 'YScale', 'log');

semilogy(ax1, lam_seq, crit_seq, 'o-', ...
    'Color', C_nash, 'MarkerFaceColor', C_nash, 'LineWidth', LW, ...
    'MarkerSize', MS, 'DisplayName', 'Nash stationarity metric');
yline(ax1, opts.nash_kkt_tol, ':', '$\tau_{\mathrm N}$', ...
    'Interpreter', 'latex', 'Color', [0.2 0.2 0.2], ...
    'FontName', FN, 'FontSize', 7.2, 'LabelHorizontalAlignment', 'left', ...
    'HandleVisibility', 'off');
plot(ax1, seed_lam, seed_crit, 'p', 'Color', C_seed, ...
    'MarkerFaceColor', C_seed, 'MarkerSize', 12, 'LineWidth', 0.8, ...
    'DisplayName', 'Nash-selected initial point');
plot(ax1, lam_star, max(min(crit_seq), 1e-5), 'd', 'Color', C_newt, ...
    'MarkerFaceColor', C_newt, 'MarkerSize', 8.5, 'LineWidth', 0.8, ...
    'DisplayName', 'SNB solution');

xline(ax1, lam_star, ':', '$\lambda^*$', 'Interpreter', 'latex', ...
    'Color', C_newt, 'FontName', FN, 'FontSize', 7.2, ...
    'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left', ...
    'HandleVisibility', 'off');
text(ax1, 3.65, 0.032, ...
    {'Nash metric selects', 'the initial point'}, ...
    'FontName', FN, 'FontSize', 7.2, 'Color', 'black', ...
    'HorizontalAlignment', 'right');
text(ax1, lam_star - 0.12, 0.0022, ...
    sprintf('$\\min |V|=%.3f$', nose_vm), ...
    'Interpreter', 'latex', 'FontName', FN, 'FontSize', 7.2, ...
    'Color', 'black', 'HorizontalAlignment', 'right');

xlabel(ax1, 'Loading parameter $\lambda$', 'Interpreter', 'latex', ...
    'FontSize', FS, 'FontName', FN, 'Color', 'black');
ylabel(ax1, 'Nash stationarity index $\rho_{\mathrm N}(\lambda)=\|J_\gamma^\top\widehat{\mathbf w}\|_\infty/\max\{1,\|\widehat{\mathbf w}\|_\infty\}$', ...
    'Interpreter', 'latex', 'FontSize', FS, 'FontName', FN, 'Color', 'black');
title(ax1, 'Nash-Support-Guided Warm Start on IEEE-30', ...
    'FontName', FN, 'FontSize', TFS, 'FontWeight', 'bold', 'Color', 'black');
leg = legend(ax1, 'show', 'Location', 'southwest', 'Interpreter', 'latex', ...
    'FontSize', 6.8, 'FontName', FN, 'Box', 'on');
try
    leg.BoxFace.ColorType = 'truecoloralpha';
    leg.BoxFace.ColorData = uint8([255 255 255 220].');
end
leg.TextColor = 'black';
leg.EdgeColor = 'black';
grid(ax1, 'on'); academic_style(ax1, 0.28);
set(ax1, 'Layer', 'top', 'XMinorGrid', 'on', 'YMinorGrid', 'on', ...
    'GridAlpha', 0.50, 'MinorGridAlpha', 0.28, ...
    'GridLineStyle', ':', 'MinorGridLineStyle', ':');
xlim(ax1, [0, lam_star * 1.06]);
ylim(ax1, [1e-3, 0.6]);
exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_warm_start.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Saved: fig_warm_start.pdf (Nash seed %.5f, lambda* %.5f)\n', seed_lam, lam_star);

function mpct = make_target_case_local(mpcb)
define_constants;
mpct = mpcb;
mpct.bus(:, PD) = mpct.bus(:, PD) * 2;
mpct.bus(:, QD) = mpct.bus(:, QD) * 2;
mpct.gen(:, PG) = mpct.gen(:, PG) * 2;
end
