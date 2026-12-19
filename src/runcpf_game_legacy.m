function [lambda_star, x_star, history] = runcpf_game_legacy(basecasedata, targetcasedata, mpopt, game_opts)
%RUNCPF_GAME_LEGACY  Legacy fixed-point BRI implementation (baseline).
%   Iterates the response loading factor lambda_G against the maximum
%   supportable imposed demand stress lambda_D. The direct solver is the
%   reported method; this routine is retained for diagnostics only.

if nargin < 4 || isempty(game_opts)
    game_opts = struct();
end
lambda_G_lb   = get_opt(game_opts, 'lambda_G_lb',   0);
lambda_G_ub   = get_opt(game_opts, 'lambda_G_ub',   10);
lambda_G_init = get_opt(game_opts, 'lambda_G_init', []);
tol           = get_opt(game_opts, 'tol',       1e-4);
max_iter      = get_opt(game_opts, 'max_iter',  50);
verbose       = get_opt(game_opts, 'verbose',   1);

mpopt_cpf = mpoption(mpopt, ...
    'cpf.stop_at',    'NOSE', ...
    'cpf.step',       0.2, ...
    'cpf.step_max',   1.0, ...
    'cpf.step_min',   1e-4, ...
    'cpf.adapt_step', 1, ...
    'cpf.plot.level', 0, ...
    'out.all',        0, ...
    'verbose',        0);

mpcbase   = loadcase(basecasedata);
mpctarget = loadcase(targetcasedata);

history.lambda_G = zeros(max_iter + 1, 1);
history.lambda_D = zeros(max_iter + 1, 1);

if ~isempty(lambda_G_init)
    lambda_G = min(max(lambda_G_init, lambda_G_lb), lambda_G_ub);
else
    lambda_G = lambda_G_lb;
end
[lambda_D, V_opt] = gen_player_best_response(lambda_G, mpcbase, mpctarget, mpopt_cpf);

history.lambda_G(1) = lambda_G;
history.lambda_D(1) = lambda_D;

if verbose
    fprintf('\n=== CPF Game Legacy: Fixed-Point BRI ===\n');
    fprintf('%5s  %12s  %12s  %12s\n', 'Iter', 'lambda_G', 'lambda_D', '|lambda_D-lambda_G|');
    fprintf('%5d  %12.6f  %12.6f  %12.6e\n', 0, lambda_G, lambda_D, abs(lambda_D - lambda_G));
end

for iter = 1:max_iter
    lambda_G_new = min(max(lambda_D, lambda_G_lb), lambda_G_ub);
    [lambda_D_new, V_opt] = gen_player_best_response(lambda_G_new, mpcbase, mpctarget, mpopt_cpf);

    nash_gap = abs(lambda_D_new - lambda_G_new);
    history.lambda_G(iter + 1) = lambda_G_new;
    history.lambda_D(iter + 1) = lambda_D_new;

    if verbose
        fprintf('%5d  %12.6f  %12.6f  %12.6e\n', iter, lambda_G_new, lambda_D_new, nash_gap);
    end

    lambda_G = lambda_G_new;
    lambda_D = lambda_D_new;

    if nash_gap < tol
        if verbose
            fprintf('Converged at iteration %d, lambda*=%.6f\n', iter, lambda_D);
        end
        break;
    end

    if iter == max_iter
        warning('runcpf_game_legacy: maximum iterations reached without convergence. Nash gap = %.4e', nash_gap);
    end
end

history.lambda_G = history.lambda_G(1:iter + 1);
history.lambda_D = history.lambda_D(1:iter + 1);
history.response_loading = history.lambda_G;
history.imposed_stress = history.lambda_D;
history.method = 'legacy';

lambda_star = lambda_D;
x_star = V_opt;
end


function val = get_opt(s, field, default)
if isfield(s, field)
    val = s.(field);
else
    val = default;
end
end
