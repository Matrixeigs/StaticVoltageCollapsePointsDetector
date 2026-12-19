%% gen_fig_theory_bridge.m
% Publication figure: Nash game -> extended functional -> direct SNB bridge.

cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
FN = 'Times New Roman';
fig = figure('Units', 'centimeters', 'Position', [2 2 17 10], 'Color', 'white');
ax = axes(fig, 'Position', [0 0 1 1]);
axis(ax, [0 1 0 1]);
axis(ax, 'off');
hold(ax, 'on');

blue = [0.07 0.28 0.52];
red = [0.70 0.14 0.13];
green = [0.12 0.46 0.28];
gold = [0.80 0.50 0.08];
gray = [0.32 0.32 0.32];
light_blue = [0.91 0.95 0.99];
light_red = [0.99 0.93 0.92];
light_green = [0.91 0.97 0.93];
light_gold = [1.00 0.96 0.86];

boxes = [
    0.045 0.58 0.235 0.27
    0.385 0.58 0.235 0.27
    0.720 0.58 0.235 0.27
    0.385 0.15 0.235 0.27
];
fills = [light_blue; light_gold; light_red; light_green];
edges = [blue; gold; red; green];
titles = {
    'Nash Loading Game'
    'Row-Wise Support'
    'Extended Functional'
    'Direct SNB System'
};
body = {
    {'$\lambda_{\mathcal D}$: imposed demand stress', '$\lambda_{\mathcal G}$: response'}
    {'$h_i=-T_i/G_i$', 'row-supported demand stress'}
    {'$\max_x \min_i h_i(x,\lambda_{\mathcal G})$', 'worst-row support'}
    {'$f(x,\lambda)=0$', '$J(x)^\top w=0,\ e_k^\top w=1$'}
};

for i = 1:4
    draw_box(ax, boxes(i, :), fills(i, :), edges(i, :));
    xmid = boxes(i, 1) + boxes(i, 3)/2;
    text(xmid, boxes(i, 2) + boxes(i, 4) - 0.055, titles{i}, ...
        'HorizontalAlignment', 'center', 'FontName', FN, 'FontWeight', 'bold', ...
        'FontSize', 11, 'Color', edges(i, :), 'Interpreter', 'none');
    text(xmid, boxes(i, 2) + 0.145, body{i}{1}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', FN, 'FontSize', 9.4, 'Color', 'black', 'Interpreter', 'latex');
    text(xmid, boxes(i, 2) + 0.082, body{i}{2}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', FN, 'FontSize', 9.1, 'Color', 'black', 'Interpreter', 'latex');
end

draw_arrow(ax, [0.285 0.715], [0.378 0.715], gray);
draw_arrow(ax, [0.625 0.715], [0.713 0.715], gray);
draw_arrow(ax, [0.837 0.575], [0.624 0.315], gray);
draw_arrow(ax, [0.382 0.315], [0.278 0.575], gray);

text(0.332, 0.766, 'test response $\lambda_{\mathcal G}$', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', 9, 'HorizontalAlignment', 'center', 'Color', gray);
text(0.668, 0.766, 'take worst row', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', 9, 'HorizontalAlignment', 'center', 'Color', gray);
text(0.786, 0.405, 'all-active KKT', 'Interpreter', 'latex', ...
    'FontName', FN, 'FontSize', 9, 'HorizontalAlignment', 'center', ...
    'Rotation', -38, 'Color', gray);
text(0.226, 0.405, {'fixed point', '$\lambda_{\mathcal G}=\lambda_{\mathcal D}$'}, ...
    'Interpreter', 'latex', 'FontName', FN, 'FontSize', 9, ...
    'HorizontalAlignment', 'center', 'Rotation', 52, 'Color', gray);

annotation(fig, 'textbox', [0.135 0.035 0.73 0.095], ...
    'String', 'The game is an interpretation layer: it generates the max-min functional; computation solves the resulting square SNB equations directly.', ...
    'FontName', FN, 'FontSize', 9.1, 'Color', [0.16 0.16 0.16], ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'EdgeColor', [0.72 0.72 0.72], 'BackgroundColor', [0.985 0.985 0.985], ...
    'LineWidth', 0.6, 'Margin', 6);

exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_theory_bridge.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_theory_bridge.pdf\n');

function draw_box(ax, pos, face, edge)
rectangle(ax, 'Position', pos, 'Curvature', 0.035, ...
    'FaceColor', face, 'EdgeColor', edge, 'LineWidth', 1.15);
end

function draw_arrow(ax, p1, p2, color)
dp = p2 - p1;
quiver(ax, p1(1), p1(2), dp(1), dp(2), 0, ...
    'Color', color, 'LineWidth', 1.1, 'MaxHeadSize', 0.24, 'AutoScale', 'off');
end
