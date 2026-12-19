%% gen_fig_validation_dashboard.m
% Publication dashboard: accuracy, speedup, and work reduction.

cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
load(fullfile(cpf_root, 'data', 'extended_scalability.mat'), 'results');

ok = results.converged == 1;
names = results.display_name(ok);
nb = results.n_bus(ok);
lam_cpf = results.lam_cpf(ok);
lam_dir = results.lam_dir(ok);
err = results.err(ok);
t_cpf = results.t_cpf(ok);
t_dir = results.t_dir(ok);
steps = results.n_cpf_steps(ok);
newton = results.n_newton(ok);
speedup = t_cpf ./ t_dir;

FN = 'Times New Roman';
FS = 6.8;
TFS = 7.4;
LFS = 6.3;
LW_GRID = 0.28;
blue = [0.05 0.29 0.54];
red = [0.72 0.16 0.13];
green = [0.12 0.48 0.30];
gray = [0.30 0.30 0.30];

fig = figure('Units', 'centimeters', 'Position', [1 1 18.5 13.8], 'Color', 'white');
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl, 1);
scatter(ax1, lam_cpf, lam_dir, 34 + 0.010 * nb, nb, 'filled', ...
    'MarkerEdgeColor', 'white', 'LineWidth', 0.45);
hold(ax1, 'on');
lims = [min([lam_cpf(:); lam_dir(:)]) max([lam_cpf(:); lam_dir(:)])];
pad = 0.04 * diff(lims);
plot(ax1, lims + [-pad pad], lims + [-pad pad], '--', 'Color', gray, 'LineWidth', 0.9);
axis(ax1, [lims(1)-pad lims(2)+pad lims(1)-pad lims(2)+pad]);
axis(ax1, 'square');
cb1 = colorbar(ax1); cb1.Label.String = 'Buses'; cb1.Label.FontName = FN; cb1.Color = 'black';
cb1.FontSize = LFS; cb1.Label.FontSize = FS;
xlabel(ax1, 'CPF $\lambda^*$', 'Interpreter', 'latex', 'FontName', FN, 'FontSize', FS);
ylabel(ax1, 'Direct $\lambda^*$', 'Interpreter', 'latex', 'FontName', FN, 'FontSize', FS);
title(ax1, '(a) CPF agreement', 'Interpreter', 'latex', 'FontName', FN, ...
    'FontWeight', 'bold', 'FontSize', TFS);
apply_dashboard_style(ax1, FS, LW_GRID);
ax1.Title.Color = [0 0 0];

ax2 = nexttile(tl, 2);
bar(ax2, 1:numel(err), max(err, 1e-16), 0.74, 'FaceColor', blue, 'EdgeColor', 'none');
set(ax2, 'YScale', 'log', 'XTick', 1:numel(names), 'XTickLabel', short_labels(names), ...
    'XTickLabelRotation', 42);
yline(ax2, 1e-8, ':', '$10^{-8}$', 'Interpreter', 'latex', ...
    'Color', gray, 'LineWidth', 0.9, 'LabelHorizontalAlignment', 'left');
ylabel(ax2, '$|\Delta\lambda^*|$ (p.u.)', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', FS);
title(ax2, '(b) Nose-point error', 'Interpreter', 'latex', 'FontName', FN, ...
    'FontWeight', 'bold', 'FontSize', TFS);
ylim(ax2, [1e-12 1e-6]);
apply_dashboard_style(ax2, FS, LW_GRID);
ax2.Title.Color = [0 0 0];

ax3 = nexttile(tl, 3);
bar(ax3, 1:numel(speedup), speedup, 0.74, 'FaceColor', green, 'EdgeColor', 'none');
set(ax3, 'XTick', 1:numel(names), 'XTickLabel', short_labels(names), ...
    'XTickLabelRotation', 42);
ylabel(ax3, 'Speedup $t_{\rm CPF}/t_{\rm Direct}$', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', FS);
title(ax3, '(c) Runtime reduction', 'Interpreter', 'latex', 'FontName', FN, ...
    'FontWeight', 'bold', 'FontSize', TFS);
for i = 1:numel(speedup)
    if speedup(i) >= 20 || i == numel(speedup)
        text(ax3, i, speedup(i) + 2.0, sprintf('%.0fx', speedup(i)), ...
            'HorizontalAlignment', 'center', 'FontName', FN, 'FontSize', LFS, 'Color', 'black');
    end
end
ylim(ax3, [0 max(speedup) * 1.22]);
apply_dashboard_style(ax3, FS, LW_GRID);
ax3.Title.Color = [0 0 0];

ax4 = nexttile(tl, 4);
semilogy(ax4, nb, steps, 'o-', 'Color', blue, 'MarkerFaceColor', blue, ...
    'LineWidth', 1.7, 'MarkerSize', 5.5, 'DisplayName', 'CPF steps');
hold(ax4, 'on');
semilogy(ax4, nb, newton, 's-', 'Color', red, 'MarkerFaceColor', red, ...
    'LineWidth', 1.7, 'MarkerSize', 5.5, 'DisplayName', 'Direct Newton');
xlabel(ax4, 'Number of buses $n$', 'Interpreter', 'latex', 'FontName', FN, 'FontSize', FS);
ylabel(ax4, 'Iterations / continuation steps', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', FS);
title(ax4, '(d) Work reduction mechanism', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontWeight', 'bold', 'FontSize', TFS);
leg = legend(ax4, 'Location', 'northwest', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', LFS, 'Box', 'on');
set_transparent_legend_local(leg);
ylim(ax4, [1 max(steps) * 1.6]);
apply_dashboard_style(ax4, FS, LW_GRID);
ax4.Title.Color = [0 0 0];

title(tl, 'Direct SNB-CPF Validation Summary', 'FontName', FN, ...
    'FontSize', 8.2, 'FontWeight', 'bold', 'Color', 'black');

exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_validation_dashboard.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_validation_dashboard.pdf\n');

function labels = short_labels(names)
labels = names;
for k = 1:numel(labels)
    labels{k} = strrep(labels{k}, 'PEGASE-', 'P-');
    labels{k} = strrep(labels{k}, 'IEEE-', '');
end
end

function apply_dashboard_style(ax, fs, lw_grid)
academic_style(ax, lw_grid);
set(ax, 'FontSize', fs, 'Layer', 'top', ...
    'XMinorGrid', 'on', 'YMinorGrid', 'on', ...
    'MinorGridAlpha', 0.32, 'GridAlpha', 0.55, ...
    'GridLineStyle', ':', 'MinorGridLineStyle', ':');
grid(ax, 'on');
end

function set_transparent_legend_local(leg)
try
    leg.BoxFace.ColorType = 'truecoloralpha';
    leg.BoxFace.ColorData = uint8([255 255 255 225].');
catch
end
leg.TextColor = 'black';
leg.EdgeColor = [0.25 0.25 0.25];
end
