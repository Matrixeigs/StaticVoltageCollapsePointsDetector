function [lambda_star, x_star, history] = runcpf_game(basecasedata, targetcasedata, mpopt, game_opts)
%RUNCPF_GAME  Main entry for Nash-derived direct CPF nose solver.
%
%   Default solver is the direct KKT/Newton method (direct_nose_point),
%   which computes the interpreted equilibrium/turning point in one shot.
%   Here lambda_D is the imposed demand-side stress and lambda_G is the
%   generation/network response; both coincide at the solved SNB point.
%   Legacy BRI implementation is preserved for baseline comparison.
%
%   game_opts fields:
%     .solver      'direct' (default), 'smooth', or 'legacy'
%     .verbose     0/1
%   Direct and smooth modes forward direct_nose_point options.
%   Smooth mode accepts .gamma and .regulated_buses and returns the hard
%   event separately as history.critical_event.
%   For legacy mode:
%     same options as runcpf_game_legacy

if nargin < 3 || isempty(mpopt)
    mpopt = mpoption('out.all', 0, 'verbose', 0);
end
if nargin < 4 || isempty(game_opts)
    game_opts = struct();
end

solver  = lower(get_opt(game_opts, 'solver', 'direct'));
verbose = get_opt(game_opts, 'verbose', 1);

switch solver
    case {'legacy', 'bri'}
        [lambda_star, x_star, history] = runcpf_game_legacy( ...
            basecasedata, targetcasedata, mpopt, game_opts);
        history.method = 'legacy';

    case {'direct', 'smooth'}
        opts = game_opts;
        if strcmp(solver, 'smooth')
            opts.model = 'smooth';
        end
        [lambda_star, x_star, info] = direct_nose_point( ...
            basecasedata, targetcasedata, mpopt, opts);

        history.method = 'direct';
        if strcmp(info.model, 'smooth')
            history = info;
            history.method = 'smooth';
        end
        history.lambda_G = lambda_star;
        history.lambda_D = lambda_star;
        history.response_loading = lambda_star;
        history.imposed_stress = lambda_star;
        history.n_iter = info.n_iter;
        history.converged = info.converged;
        history.residual_history = info.residual_history;
        history.et = info.et;

        if verbose
            fprintf('\n=== CPF Game: %s KKT/Newton Mode ===\n', info.model);
            fprintf('Converged=%d, lambda*=%.6f, Newton steps=%d, time=%.3fs\n', ...
                info.converged, lambda_star, info.n_iter, info.et);
        end
    otherwise
        error('runcpf_game:Solver', 'Unknown solver "%s".', solver);
end

end

%% ---- Helper: get field from struct with default -------------------------
function val = get_opt(s, field, default)
    if isfield(s, field)
        val = s.(field);
    else
        val = default;
    end
end
