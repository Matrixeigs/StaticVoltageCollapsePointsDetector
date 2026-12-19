function [lam_star, V_star, info] = direct_nose_point(mpcb, mpct, mpopt, opts)
%DIRECT_NOSE_POINT  Loadability limit via damped Newton on SNB system.
%
%   Solves the interpreted Nash loading equilibrium directly by Newton
%   iteration on the augmented saddle-node bifurcation system, without CPF
%   curve tracing. In the paper's semantics, lambda_D is the imposed
%   demand-side stress and lambda_G is the generation/network response.
%   At the interpreted fixed point, lambda_D = lambda_G = lambda* and the
%   equations reduce to the classical direct SNB conditions.
%
%   THEOREM (paper).  At the interpreted equilibrium of the two-player game
%       (lambda_G*, x*, lambda_D*) with lambda_G* = lambda_D* = lambda*,
%   the response-side support KKT system has all nu epigraph constraints
%   active, so the active-set Lagrange multipliers mu rescale to the LEFT
%   NULL VECTOR of the power-flow Jacobian J(x*, lambda*). Equivalently,
%   the game-derived stationarity reduces to the standard loadability
%   singularity condition
%
%       F(x, w, lambda) = [ f(x, lambda) ;   J(x)' * w ;   e_k' * w - 1 ] = 0
%
%   solvable by Newton's method with QUADRATIC convergence.
%
%   Smooth Nash solves retry smaller initial loading targets if augmented
%   Newton fails. Warm PF steps can share an AMD ordering. Accepted
%   line-search states carry their Jacobian and residual.
%
%   Inputs:
%     mpcb       base-case MATPOWER struct
%     mpct       target-case MATPOWER struct (defines load+gen direction)
%     mpopt      MATPOWER options (default mpoption)
%     opts       struct, optional:
%         .tol       Newton residual tolerance (default 1e-8)
%         .max_iter  max Newton iterations (default 30)
%         .verbose   0/1 (default 0)
%         .lambda0   first requested loading target (default 1.0)
%         .adaptive_lambda0  retry failed smooth Nash solves (default true)
%         .lambda0_factors   decreasing positive multipliers beginning at 1
%         .warm_start_mode  'nash_support' (default) or 'pf'
%         .reuse_pf_order   reuse the sparse PF ordering (default true)
%         .model            'fixed' (default) or 'smooth' (reactive limits)
%         .gamma            full Q-V transition width in p.u. (smooth mode)
%         .regulated_buses  external IDs of selected non-reference PV buses
%
%   Outputs:
%     lam_star   fixed-model SNB or finite-gamma smooth fold loading
%     V_star     complex voltage vector at lam_star (length nb)
%     info       struct: .n_iter, .residual_history, .converged, .et
%                .lambda0_attempts records the actual target trials in smooth mode.
%                .total_newton_iterations, .total_pf_attempts and .warm_start_time
%                include all retries. .n_updates describes the returned attempt.
%                .critical_event describes the hard model in smooth mode.

if nargin < 3 || isempty(mpopt),  mpopt = mpoption('out.all', 0, 'verbose', 0); end
if nargin < 4 || isempty(opts), opts = struct(); end
mode = validatestring(get_opt_field(opts, 'model', 'fixed'), {'fixed', 'smooth'});
smooth = strcmp(mode, 'smooth');
lam0     = get_opt_field(opts, 'lambda0',  1.0);
init_perturb   = get_opt_field(opts, 'init_perturb',   0);   
rng_seed       = get_opt_field(opts, 'rng_seed',       []);   
warm_start_mode = lower(get_opt_field(opts, 'warm_start_mode', 'nash_support'));
nash_warm = any(strcmp(warm_start_mode, {'nash', 'nash_support', 'support'}));
enable_gamma_fallback = get_opt_field(opts, 'enable_gamma_fallback', true);
has_seed = smooth && isfield(opts, 'seed') && ~isempty(opts.seed);

t_start = tic;
order = [];
x_start = []; J_start = [];
reuse_pf_order = get_opt_field(opts, 'reuse_pf_order', true);
if smooth
    if has_seed
        seed_opts = opts;
        seed_opts.run_base_pf = false;
        [model, ~] = build_smooth_pf_model(mpcb, mpct, mpopt, seed_opts);
        V = model.V0;
        pf_ok = true;
    else
        [model, x_start] = build_smooth_pf_model(mpcb, mpct, mpopt, opts);
    end
    if ~has_seed && init_perturb > 0
        if ~isempty(rng_seed), rng(rng_seed); end
        x_start(model.idx.va) = x_start(model.idx.va) + ...
            init_perturb * (2*rand(numel(model.idx.va),1) - 1);
        x_start(model.idx.vm) = x_start(model.idx.vm) .* ...
            (1 + init_perturb * (2*rand(numel(model.idx.vm),1) - 1));
    end
    solve_warm = @(lam, Vseed, xseed, ord) smooth_warm_pf( ...
        model, lam, xseed, mpopt, reuse_pf_order, ord);
    if ~has_seed
        [V, x_start, J_start, pf_ok, order] = solve_warm(0, [], x_start, order);
    end
    trial_F = @(x, w, lam, Vref, k) eval_smooth_F(model, x, w, lam, k);
    hess_action = @(x, Vnow, w, lam) smooth_weighted_hessian(model, x, w, lam);
else
    [V, pf_ok, model] = fixed_base_case(mpcb, mpct, mpopt, init_perturb, rng_seed);
    nb = size(model.Ybus, 1);
    n = numel(model.fl);
    x_start = fixed_state(V, model);
    J_start = [];
    solver = mpopt.pf.nr.lin_solver;
    reuse_order = reuse_pf_order && mpopt.verbose == 0 && ...
        (strcmp(solver, 'LU3') || (isempty(solver) && n > 10 && ~have_feature('octave')));
    zero_dS = sparse(nb, nb);
    solve_warm = @(lam, Vseed, xseed, ord) fixed_warm_pf(model, lam, ...
        Vseed, mpopt, reuse_order, ord, zero_dS, nash_warm);
    trial_F = @(x, w, lam, Vref, k) eval_F(x, w, lam, model, Vref, k);
    hess_action = @(x, Vnow, w, lam) hessian_JTw(model.Ybus, Vnow, ...
        w, model.pv, model.pq, nb);
end
if ~pf_ok
    error('direct_nose_point:BasePF', '%s base-case power flow did not converge.', mode);
end
% Reuse the same solved base PF, predictor and ordering across cold restarts.
% Each target gets its own ramp, bracket, Nash candidates and Newton state.
base = struct('V',V, 'x',x_start, 'J',J_start, 'order',order, ...
    'mode',mode, 'has_seed',has_seed, 'warm_start_mode',warm_start_mode, ...
    'nash_warm',nash_warm, 'solve_warm',solve_warm, ...
    'trial_F',trial_F, 'hess_action',hess_action);
targets = lam0;
if smooth && nash_warm && ~has_seed && get_opt_field(opts,'adaptive_lambda0',true)
    factors = get_opt_field(opts,'lambda0_factors',[1 .5 .2 .1 .05 .03 .02 .01 .005]);
    validateattributes(factors,{'numeric'},{'real','vector','finite','positive'});
    if factors(1) ~= 1 || any(diff(double(factors(:))) >= 0)
        error('direct_nose_point:Lambda0Factors', ...
            'lambda0_factors must start at 1 and be strictly decreasing.');
    end
    validateattributes(lam0,{'numeric'},{'real','scalar','finite','positive'});
    targets = double(lam0) * double(factors(:).');
end

attempts = struct([]);
limit = inf;
for k = 1:numel(targets)
    if k > 1 && (targets(k) >= limit || targets(k) <= 0), continue; end
    if k > 1 && get_opt_field(opts,'verbose',0)
        fprintf('Restarting smooth Nash warm start at lambda0 = %.8g\n',targets(k));
    end
    trial_start = tic;
    [lam_star,V_star,info] = solve_from_base(model,base,opts,targets(k));
    if ~smooth, break; end
    ws = info.warm_start;
    attempts(end+1).target = targets(k); %#ok<AGROW>
    attempts(end).first_trial = ws.first_trial;
    attempts(end).lambda_seed = info.lambda_seed;
    attempts(end).rho = ws.nash_crit_seed;
    attempts(end).converged = info.converged;
    attempts(end).residual = info.residual_history(end);
    attempts(end).n_updates = info.n_updates;
    attempts(end).pf_attempts = ws.pf_attempts;
    attempts(end).warm_time = info.warm_start_time;
    attempts(end).elapsed = toc(trial_start);
    % Classification is a separate local test. Never reselect a converged
    % smooth fold based on a LIB/SNB label or an external reference margin.
    if info.converged, break; end
    % Skip requests that would repeat the same tangent-capped first step.
    % After a rejected first step, leave room for one full 1.5x ramp
    % increase. A failed PF bracket is not a physical loading bound.
    limit = ws.first_trial;
    if ws.ramp_count == 0 && any(targets(k+1:end) < limit/1.5)
        limit = limit/1.5;
    end
    clear ws
end
if smooth
    tot_it = sum([attempts.n_updates]);
    tot_pf = sum([attempts.pf_attempts]);
    tot_warm = sum([attempts.warm_time]);
    % Try gamma continuation only once, after the loading targets run out.
    if ~info.converged && ~has_seed && enable_gamma_fallback && ...
            ~isempty(model.gamma) && max(model.gamma) - min(model.gamma) < 1e-14 && ...
            model.gamma(1) < 0.02
        target_gamma = model.gamma(1);
        gpath = 0.02;
        while gpath(end) * 0.25 > target_gamma * (1 + 1e-12)
            gpath(end + 1) = gpath(end) * 0.25; %#ok<AGROW>
        end
        gpath(end + 1) = target_gamma;
        retry_opts = opts;
        retry_opts.enable_gamma_fallback = false;
        retry_opts.adaptive_lambda0 = false;
        retry_opts.lambda0 = attempts(end).target;
        retry_opts.seed = [];
        flog = [];
        fallback_ok = true;
        for gj = 1:numel(gpath)
            retry_opts.gamma = gpath(gj);
            [lr, Vr, ir] = direct_nose_point(mpcb, mpct, mpopt, retry_opts);
            tot_it = tot_it + ir.n_updates;
            tot_pf = tot_pf + ir.warm_start.pf_attempts;
            tot_warm = tot_warm + ir.warm_start_time;
            flog = [flog; struct('gamma', gpath(gj), 'converged', ir.converged, ...
                'lambda', lr, 'n_updates', ir.n_updates, ...
                'pf_attempts', ir.warm_start.pf_attempts, 'et', ir.et)]; %#ok<AGROW>
            if ~ir.converged
                fallback_ok = false;
                break;
            end
            retry_opts.seed = struct('x', ir.state, 'lambda', lr);
        end
        if fallback_ok
            lam_star = lr;
            V_star = Vr;
            info = ir;
        end
        info.gamma_fallback = struct('used', true, 'steps', flog);
    end
    info.lambda0_requested = lam0;
    info.lambda0_used = attempts(end).target;
    info.lambda0_attempts = attempts;
    info.total_newton_iterations = tot_it;
    info.total_pf_attempts = tot_pf;
    info.warm_start_time = tot_warm;
end
info.et = toc(t_start);
end

function [lam_star,V_star,info] = solve_from_base(model,base,opts,lam0)
V = base.V; x_start = base.x; J_start = base.J; order = base.order;
mode = base.mode; smooth = strcmp(mode,'smooth'); has_seed = base.has_seed;
warm_start_mode = base.warm_start_mode; nash_warm = base.nash_warm;
solve_warm = base.solve_warm; trial_F = base.trial_F; hess_action = base.hess_action;
fl = model.fl; n = numel(fl); nb = numel(V);
tol      = get_opt_field(opts, 'tol',      1e-8);
max_iter = get_opt_field(opts, 'max_iter', 30);
verbose  = get_opt_field(opts, 'verbose',  0);
store_iterates = get_opt_field(opts, 'store_iterates', false);  
beta_ls        = get_opt_field(opts, 'beta_ls',        0.5);   
sigma_ls       = get_opt_field(opts, 'sigma_ls',       1e-4); 
ls_max         = get_opt_field(opts, 'ls_max',         8);    
nm_window      = get_opt_field(opts, 'nm_window',      1);    
nash_inv_iters   = get_opt_field(opts, 'nash_inv_iters', 5);
nash_kkt_tol     = get_opt_field(opts, 'nash_kkt_tol', 1e-4);
nash_bracket_tol = get_opt_field(opts, 'nash_bracket_tol', 5e-4);
nash_min_bisect  = get_opt_field(opts, 'nash_min_bisect', 4);    
nash_max_bisect  = get_opt_field(opts, 'nash_max_bisect', 12);
pf_bisect_steps  = get_opt_field(opts, 'pf_bisect_steps', 12);   
nash_early_stop  = get_opt_field(opts, 'nash_early_stop', true);

%% ---- Nash-guided branch-aware warm start ------------------------------
%   Walk PF up from lambda=0 until loss of PF convergence, while tracking the
%   Nash stationarity metric ||J'w||_inf/max(1,||w||_inf). The final seed
%   remains on the upper branch, and the best Nash multiplier candidate is
%   reused for the augmented Newton solve when it corresponds to that seed.
warm_t0 = tic;
warm_info = struct();
warm_info.mode = warm_start_mode;
warm_info.nash_enabled = nash_warm;
warm_info.first_trial = nan;
warm_info.ramp_lam = [];       
warm_info.ramp_crit = [];      
warm_info.bisect_lam = [];     
warm_info.bisect_crit = [];    
warm_info.bisect_ok = [];
warm_info.pf_attempts = 0;     
warm_info.pf_success = 0;
warm_info.pf_fail = 0;
warm_info.ramp_count = 0;
warm_info.bisect_count = 0;
warm_info.best_crit = inf;
warm_info.best_lambda = 0;
warm_info.best_w = [];
warm_info.best_V = V;
warm_info.cand_lambda = [];   
warm_info.cand_crit = [];
warm_info.cand_w = {};
warm_info.cand_V = {};
warm_info.cand_in_final_bracket = [];
warm_info.seed_source = 'pf';        

if has_seed
    x = opts.seed.x(:);
    lam = opts.seed.lambda;
    if numel(x) ~= model.N
        error('direct_nose_point:SeedSize', 'Provided smooth seed has wrong state dimension.');
    end
    lam_lo = lam;
    lam_hi = lam;
    warm_info.best_lambda = lam;
    warm_info.seed_source = 'provided_gamma_seed';
    [f, J, ~, ~, V] = eval_smooth_pf_model(model, x, lam);
    warm_info.best_V = V;
    warm_info.lambda_seed = lam;
    warm_info.bracket_upper = lam;
    warm_info.bracket_width = 0;
    warm_info.elapsed = toc(warm_t0);
else
lam_lo = 0;            V_lo = V;
x_lo = x_start;
J_lo = J_start;
lam_hi = inf;
lam_try = lam0;
Vc = V;
xc = x_start;
nash_stop = false;
cand_x = {};
ramp_budget = 20;
if smooth, ramp_budget = 150; end
for ramp = 1:ramp_budget
    warm_info.pf_attempts = warm_info.pf_attempts + 1;
    x_pred = xc;
    if smooth
        [lam_try, x_pred] = smooth_warm_prediction(model, lam_lo, lam_try, xc, J_lo);
    end
    if ramp == 1, warm_info.first_trial = lam_try; end
    [V_new, x_new, J_new, ok, order] = solve_warm(lam_try, Vc, x_pred, order);
    if smooth && ok
        ok = local_warm_correction(model, xc, x_pred, x_new);
    end
    if ok
        warm_info.pf_success = warm_info.pf_success + 1;
        warm_info.ramp_count = warm_info.ramp_count + 1;
        lam_lo = lam_try;   V_lo = V_new;   x_lo = x_new;
        J_lo = J_new;
        Vc = V_new;         xc = x_new;
        if nash_warm
            [crit_try, w_try_nash] = nash_stationarity_metric(J_new, nash_inv_iters);
            warm_info.ramp_lam(end + 1, 1) = lam_try; %#ok<AGROW>
            warm_info.ramp_crit(end + 1, 1) = crit_try; %#ok<AGROW>
            warm_info.cand_lambda(end + 1, 1) = lam_try; %#ok<AGROW>
            warm_info.cand_crit(end + 1, 1) = crit_try; %#ok<AGROW>
            warm_info.cand_w{end + 1, 1} = w_try_nash; %#ok<AGROW>
            warm_info.cand_V{end + 1, 1} = V_new; %#ok<AGROW>
            cand_x{end + 1, 1} = x_new; %#ok<AGROW>
            if crit_try < warm_info.best_crit
                warm_info.best_crit = crit_try;
                warm_info.best_lambda = lam_try;
                warm_info.best_w = w_try_nash;
                warm_info.best_V = V_new;
            end
            if nash_early_stop && crit_try <= nash_kkt_tol
                warm_info.seed_source = 'nash_ramp_stationarity';
                nash_stop = true;
                break;
            end
            if crit_try < 10 * nash_kkt_tol
                lam_try = lam_try * 1.15;
            elseif crit_try < 100 * nash_kkt_tol
                lam_try = lam_try * 1.3;
            else
                lam_try = lam_try * 1.5;
            end
        else
            lam_try = lam_try * 1.5;       
        end
    else
        warm_info.pf_fail = warm_info.pf_fail + 1;
        lam_hi = lam_try;
        break;
    end
end
%   Monotone bisection from below: always keep the converged side only.
%   This yields a warm start close to the principal nose while remaining
%   on the upper (stable) branch, reducing attraction to sibling singular
%   points on other sheets.
if isfinite(lam_hi) && ~nash_stop
    if nash_warm
        max_bisect = nash_max_bisect;
    else
        max_bisect = pf_bisect_steps;
    end
    for bi = 1:max_bisect
        lam_mid = 0.5 * (lam_lo + lam_hi);
        warm_info.pf_attempts = warm_info.pf_attempts + 1;
        x_pred = x_lo;
        if smooth
            [lam_mid, x_pred] = smooth_warm_prediction(model, lam_lo, lam_mid, x_lo, J_lo);
        end
        [V_mid, x_mid, J_mid, ok_mid, order] = solve_warm(lam_mid, V_lo, x_pred, order);
        if smooth && ok_mid
            ok_mid = local_warm_correction(model, x_lo, x_pred, x_mid);
        end
        warm_info.bisect_count = warm_info.bisect_count + 1;
        warm_info.bisect_lam(end + 1, 1) = lam_mid; %#ok<AGROW>
        warm_info.bisect_ok(end + 1, 1) = ok_mid; %#ok<AGROW>
        if ok_mid
            warm_info.pf_success = warm_info.pf_success + 1;
            lam_lo = lam_mid;
            V_lo = V_mid;
            x_lo = x_mid;
            J_lo = J_mid;
            if nash_warm
                [crit_mid, w_mid_nash] = nash_stationarity_metric(J_mid, nash_inv_iters);
                warm_info.bisect_crit(end + 1, 1) = crit_mid; %#ok<AGROW>
                warm_info.cand_lambda(end + 1, 1) = lam_mid; %#ok<AGROW>
                warm_info.cand_crit(end + 1, 1) = crit_mid; %#ok<AGROW>
                warm_info.cand_w{end + 1, 1} = w_mid_nash; %#ok<AGROW>
                warm_info.cand_V{end + 1, 1} = V_mid; %#ok<AGROW>
                cand_x{end + 1, 1} = x_mid; %#ok<AGROW>
                if crit_mid < warm_info.best_crit
                    warm_info.best_crit = crit_mid;
                    warm_info.best_lambda = lam_mid;
                    warm_info.best_w = w_mid_nash;
                    warm_info.best_V = V_mid;
                end
                rel_width = (lam_hi - lam_lo) / max(1, abs(lam_lo));
                if bi >= nash_min_bisect && crit_mid <= nash_kkt_tol && ...
                        rel_width <= nash_bracket_tol
                    warm_info.seed_source = 'nash_stationarity';
                    break;
                end
            end
        else
            warm_info.pf_fail = warm_info.pf_fail + 1;
            lam_hi = lam_mid;
            if nash_warm
                warm_info.bisect_crit(end + 1, 1) = nan; %#ok<AGROW>
            end
        end
    end
end

%   Use the Nash-ranked converged candidate in the final bracket when enabled;
%   otherwise use the last accepted upper-branch PF point.
V = V_lo;
x = x_lo;
lam = lam_lo;
if nash_warm && ~isempty(warm_info.cand_lambda)
    final_width = max(1e-8, lam_hi - lam_lo + 1e-8);
    in_bracket = isfinite(warm_info.cand_crit) & ...
        abs(warm_info.cand_lambda - lam_lo) <= final_width;
    warm_info.cand_in_final_bracket = in_bracket;
    if any(in_bracket)
        idx = find(in_bracket);
        [~, rel_idx] = min(warm_info.cand_crit(idx));
        best_idx = idx(rel_idx);
    else
        [~, best_idx] = min(warm_info.cand_crit);
    end
    lam = warm_info.cand_lambda(best_idx);
    V = warm_info.cand_V{best_idx};
    x = cand_x{best_idx};
    warm_info.best_lambda = warm_info.cand_lambda(best_idx);
    warm_info.best_crit = warm_info.cand_crit(best_idx);
    warm_info.best_w = warm_info.cand_w{best_idx};
    warm_info.best_V = V;
    if ~nash_stop
        warm_info.seed_source = 'nash_min_stationarity_candidate';
    end
end
warm_info.lambda_seed = lam;
warm_info.bracket_upper = lam_hi;
warm_info.bracket_width = lam_hi - lam_lo;
warm_info.elapsed = toc(warm_t0);
%% ---- Initial guess for x and w ---------------------------------------
% Evaluate the selected seed with the same equations used for trial steps.
if smooth
    [f, J] = eval_smooth_pf_model(model, x, lam);
else
    mis = V .* conj(model.Ybus * V) - (model.Sb + lam * model.dS);
    f = [real(mis(model.pvpq)); imag(mis(model.pq))];
    J = pf_jacobian(model.Ybus, V, model.pv, model.pq);
end
end
[warm_info.support_inf_err, warm_info.support_spread, ...
    warm_info.worst_row, warm_info.lambda_support_min, ...
    warm_info.zero_eq_inf] = model_support_metrics(model, smooth, V, lam, f);

if nash_warm && ~isempty(warm_info.best_w) && ...
        abs(warm_info.best_lambda - warm_info.lambda_seed) <= ...
        max(1e-8, abs(warm_info.bracket_width) + 1e-8)
    w = warm_info.best_w;
else
    [~, w] = nash_stationarity_metric(J, 5);
end
[~, k_norm] = max(abs(w));
% The last augmented equation requires w(k_norm) = +1.
w = w / w(k_norm);
e_k = sparse(k_norm, 1, 1, n, 1);
warm_info.k_norm = k_norm;
warm_info.nash_crit_seed = norm(J.' * w, inf) / max(1, norm(w, inf));

%% ---- Newton iterations ------------------------------------------------
res_hist  = zeros(max_iter+1, 1);
converged = false;
n_updates = 0;
use_correction_merit = false;
if store_iterates
    lam_iterates = zeros(max_iter+1, 1);
    Vm_iterates  = zeros(nb, max_iter+1);
end
if verbose
    fprintf('\nDirect nose-point Newton:\n');
    fprintf('%4s  %14s  %12s\n', 'iter', '||F||_inf', 'lambda');
end

% Keep V, J and F together. Only an accepted trial replaces the current state.
F = [f; J.' * w; w(k_norm)-1];
Z = sparse(n,n);
zcol = sparse(n,1);
row3 = [sparse(1,n), e_k.', 0];
for it = 1:max_iter+1
    if store_iterates
        lam_iterates(it) = lam;
        Vm_iterates(:, it) = abs(V);
    end
    nrm = norm(F, inf);    
    res_hist(it) = nrm;

    if verbose
        fprintf('%4d  %14.6e  %12.6f\n', it-1, nrm, lam);
    end

    if nrm < tol
        converged = true;
        break;
    end
    if it == max_iter + 1
        break;
    end
    %   ---- Newton system ----
    %   [   J       0       fl  ] [dx]   [-f ]
    %   [   H(w)    J^T     0   ] [dw] = [-JTw]
    %   [   0       e_k^T   0   ] [dl]   [-rN]
    Hw = hess_action(x, V, w, lam);

    M = [J, Z, fl; Hw, J.', zcol; row3];
    if use_correction_merit
        M_factor = decomposition(M, 'lu');
        dz = M_factor \ (-F);
    else
        dz = M \ (-F);
    end
    dx = dz(1:n);
    dw = dz(n+1:2*n);
    dl = dz(2*n+1);

    %   ---- damped update (nonmonotone line search + safeguards) ----
    k0 = max(1, it - nm_window + 1);
    phi_ref = max(res_hist(k0:it));   
    step_norm = norm(dz, inf);
    ls_ok = false;
    while true
        alpha = 1;
        for ls = 1:ls_max
            x_try = x + alpha*dx;
            w_try = w + alpha*dw;
            lam_try = lam + alpha*dl;
            [F_try, ok, V_try, J_try] = trial_F(x_try, w_try, lam_try, V, k_norm);
            if ok
                if use_correction_merit
                    ls_ok = norm(M_factor \ F_try, inf) <= (1 - sigma_ls * alpha) * step_norm;
                else
                    ls_ok = norm(F_try, inf) <= phi_ref - sigma_ls * alpha * nrm;
                end
                if ls_ok, break; end
            end
            alpha = beta_ls * alpha;
        end
        if ls_ok || use_correction_merit
            break;
        end
        % Raw mismatch and stationarity can have very different scales.
        % Retry with the frozen-Jacobian merit ||M^-1 F|| and retain that
        % rule on subsequent steps. Convergence still requires ||F|| < tol.
        use_correction_merit = true;
        M_factor = decomposition(M, 'lu');
    end
    if ~ls_ok
        break;                 
    end
    n_updates = n_updates + 1;
    V = V_try;
    J = J_try;
    F = F_try;
    x   = x_try;
    w   = w_try;
    lam = lam_try;
end
V_star = V;
lam_star = lam;
[support_inf_final, support_spread_final, worst_row_final, lambda_support_min_final, ...
    zero_eq_inf_final] = ...
    model_support_metrics(model, smooth, V_star, lam_star, F(1:n));

info.n_iter           = it;          
info.n_updates        = n_updates;   
info.residual_history = res_hist(1:it);
info.converged        = converged;
info.used_correction_merit = use_correction_merit;
info.warm_start       = warm_info;
info.lambda_seed      = warm_info.lambda_seed;
info.warm_start_time  = warm_info.elapsed;
info.warm_start_mode  = warm_start_mode;
info.final_mismatch_inf = norm(F(1:n), inf);
info.final_JTw_inf = norm(F(n+1:2*n), inf);
info.final_support_inf_err = support_inf_final;
info.final_support_spread = support_spread_final;
info.final_worst_row = worst_row_final;
info.final_lambda_support_min = lambda_support_min_final;
info.final_zero_eq_inf = zero_eq_inf_final;
info.method = 'damped-newton';
info.model = mode;
if smooth
    info.gamma = model.gamma;
    info.regulated_buses = model.bus_i2e(model.regulated);
    info.q_pu = x(model.idx.q);
    info.state = x;
    info.lambda_smooth = lam_star;
    info.final_control_inf = norm(F(model.rows.control) .* model.control_scale, inf);
    if converged
        info.critical_event = classify_smooth_fold(model, x, lam_star, w, opts);
    else
        info.critical_event = struct('type', 'UNCLASSIFIED', 'lambda', nan, ...
            'message', 'Smooth augmented Newton did not converge.');
    end
    info.bif_type = info.critical_event.type;
    info.gamma_fallback = struct('used', false, 'steps', []);
end
if store_iterates
    info.lam_iterates = lam_iterates(1:it);
    info.Vm_iterates  = Vm_iterates(:, 1:it);
end

if verbose && converged
    fprintf('Converged in %d Newton iterations, lambda* = %.6f, ||F|| = %.2e\n', ...
        it, lam, res_hist(it));
end
end


%% ===================== local helpers =====================

function [V, pf_ok, model] = fixed_base_case(mpcb, mpct, mpopt, init_perturb, rng_seed)
define_constants;

%% ---- Convert to internal indexing -------------------------------------
mpcb = ext2int(loadcase(mpcb));
mpct = ext2int(loadcase(mpct));

baseMVA = mpcb.baseMVA;
[busb, genb, branchb] = deal(mpcb.bus, mpcb.gen, mpcb.branch);
[bust, gent]          = deal(mpct.bus, mpct.gen);

[ref, pv, pq] = bustypes(busb, genb);
nb  = size(busb, 1);
pvpq = [pv; pq];

[Ybus, ~, ~] = makeYbus(baseMVA, busb, branchb);

%% ---- Sbus handles -----------------------------------------------------
%   Base and target injections (S_gen - S_load).  Constant-power loads
%   assumed (Vm argument unused for constant power); robust to MATPOWER's
%   ZIP handling because we evaluate at flat Vm = 1 for direction vector.
Sb = makeSbus(baseMVA, busb, genb, mpopt, ones(nb,1));
St = makeSbus(baseMVA, bust, gent, mpopt, ones(nb,1));
dS = St - Sb;                                 % net-injection direction
[Sgen0, dSgen, Sload0, dSload] = split_loading_direction( ...
    busb, bust, genb, gent, nb, baseMVA);            

%   CPF direction b in mismatch space (real eqs at pv,pq; imag at pq).
%   This is the direct-SNB f_lambda term, not the row denominator G_i used
%   in the response-side max-min support functional.
bvec = [real(dS(pvpq));  imag(dS(pq))];       % n x 1
G_support = [real(dSload(pvpq)); imag(dSload(pq))];

%% ---- Warm-start: base-case power flow ---------------------------------
V0 = busb(:, VM) .* exp(1j * pi/180 * busb(:, VA));
if init_perturb > 0
    if ~isempty(rng_seed)
        rng(rng_seed);
    end
    dtheta = init_perturb * (2*rand(nb,1) - 1);
    dvm    = init_perturb * (2*rand(nb,1) - 1);
    V0 = (busb(:, VM) .* (1 + dvm)) .* exp(1j * (pi/180 * busb(:, VA) + dtheta));  %加随机扰动
end
onb = find(genb(:, GEN_STATUS) > 0);
gb  = genb(onb, GEN_BUS);
vcb = ones(nb,1);  vcb(pq) = 0;
kk  = find(vcb(gb));
V0(gb(kk)) = genb(onb(kk), VG) ./ abs(V0(gb(kk))) .* V0(gb(kk));

Sbus_fn = @(Vm) makeSbus(baseMVA, busb, genb, mpopt, Vm);
[V, pf_ok, ~] = newtonpf(Ybus, Sbus_fn, V0, ref, pv, pq, mpopt);
model = struct('Ybus', Ybus, 'Sb', Sb, 'dS', dS, 'fl', -bvec, ...
    'ref', ref, 'pv', pv, 'pq', pq, 'pvpq', pvpq, ...
    'Sgen0', Sgen0, 'dSgen', dSgen, 'Sload0', Sload0, 'dSload', dSload, ...
    'G_support', G_support);
end


function v = get_opt_field(s, f, default)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = default; end
end


function J = pf_jacobian(Ybus, V, pv, pq)
%PF_JACOBIAN  Standard MATPOWER power-flow Jacobian (constant-power).
[dSbus_dVa, dSbus_dVm] = dSbus_dV(Ybus, V);
pvpq = [pv; pq];
J = [ real(dSbus_dVa(pvpq, pvpq)), real(dSbus_dVm(pvpq, pq));
      imag(dSbus_dVa(pq,   pvpq)), imag(dSbus_dVm(pq,   pq)) ];
end


function Hw = hessian_JTw(Ybus, V, w, pv, pq, nb)
%HESSIAN_JTW  Computes d(J^T w)/dx using MATPOWER's d2Sbus_dV2.
%   Lagrangian-style Hessian: for the function
%       g(x) = w' * f(x) = sum_i w_i f_i(x)
%   where f = [real(mis(pvpq)); imag(mis(pq))], we have
%       w' * f = real(mis(pvpq)).' * w_P + imag(mis(pq)).' * w_Q
%              = real( mis.' * lam_complex )
%   with lam_complex(pvpq) += w_P, lam_complex(pq) += -j * w_Q.
%   Then d2Sbus_dV2(Y, V, lam_complex) returns block Hessians whose real
%   parts give d²g/dx² in the (Va, Vm) sub-blocks at (pvpq, pvpq) and
%   (pvpq, pq) etc.
npv = length(pv);  npq = length(pq);
pvpq = [pv; pq];

w_P = w(1:npv+npq);                % multipliers on real eqs at pvpq
w_Q = w(npv+npq+1:end);            % multipliers on imag eqs at pq

lam_full = zeros(nb, 1);
lam_full(pvpq) = lam_full(pvpq) + w_P;
lam_full(pq)   = lam_full(pq)   - 1j * w_Q;

[Gaa, Gav, Gva, Gvv] = d2Sbus_dV2(Ybus, V, lam_full);
% Take real parts (since g = real(...))
Gaa = real(Gaa);  Gav = real(Gav);  Gva = real(Gva);  Gvv = real(Gvv);

%   Build Hw with rows/cols ordered as x = [Va(pv); Va(pq); Vm(pq)]
%   i.e. angle block on pvpq, magnitude block on pq.
Hw = [ Gaa(pvpq, pvpq),  Gav(pvpq, pq);
       Gva(pq,   pvpq),  Gvv(pq,   pq) ];
end


function [F, ok, V, J] = eval_F(x, w, lam, model, V_ref, k_norm)
%EVAL_F  Evaluate a fixed-bus-type trial and retain its voltage and Jacobian.
pv = model.pv;
pq = model.pq;
pvpq = model.pvpq;
npv = numel(pv);
npq = numel(pq);
Ybus = model.Ybus;
Va = angle(V_ref);  Vm = abs(V_ref);
if npv, Va(pv) = x(1:npv); end
if npq
    Va(pq) = x(npv+1:npv+npq);
    Vm(pq) = x(npv+npq+1:end);
end
if any(Vm < 0.1) || any(Vm > 2.0) || any(~isfinite(x))
    F = []; V = []; J = []; ok = false; return;
end
V = Vm .* exp(1j * Va);
Smis = V .* conj(Ybus * V) - (model.Sb + lam * model.dS);
f = [real(Smis(pvpq));  imag(Smis(pq))];
J = pf_jacobian(Ybus, V, pv, pq);
JTw = J.' * w;
F = [f; JTw; w(k_norm) - 1];
ok = all(isfinite(F));
end


function x = fixed_state(V, model)
x = [angle(V(model.pvpq)); abs(V(model.pq))];
end

function [V, x, J, ok, order] = fixed_warm_pf(model, lam, V, mpopt, reuse_order, order, zero_dS, score)
[V, ok, order] = warm_pf(model.Ybus, model.Sb + lam*model.dS, V, ...
    model.ref, model.pv, model.pq, model.pvpq, mpopt, reuse_order, order, zero_dS);
x = [];
J = [];
if ok
    x = fixed_state(V, model);
    if score
        J = pf_jacobian(model.Ybus, V, model.pv, model.pq);
    end
end
end

function [F, ok, V, J] = eval_smooth_F(model, x, w, lam, k_norm)
F = [];
V = [];
J = [];
ok = all(isfinite(x)) && all(isfinite(w)) && isfinite(lam) && ...
    all(x(model.idx.vm) >= 0.1 & x(model.idx.vm) <= 2);
if ok
    [f, J, ~, ~, V] = eval_smooth_pf_model(model, x, lam);
    F = [f; J.' * w; w(k_norm)-1];
    ok = all(isfinite(F));
end
end

function H = smooth_weighted_hessian(model, x, w, lam)
[~, ~, ~, H] = eval_smooth_pf_model(model, x, lam, w, 'hessian_only');
end

function [target, prediction] = smooth_warm_prediction(model, lambda, target, x, J)
% Restrict the predicted change in angle/voltage before fixed-loading PF.
% A coarse successful PF alone can jump across a fold to another branch.
tangent = J \ (-model.fl);
prediction = x;
if all(isfinite(tangent))
    voltage_rate = norm(tangent(model.idx.network), inf);
    step = min(target - lambda, 0.08 / max(voltage_rate, eps));
    target = lambda + step;
    prediction = x + step*tangent;
end
end

function ok = local_warm_correction(model, x, prediction, corrected)
network = model.idx.network;
predicted_change = norm(prediction(network) - x(network), inf);
correction = norm(corrected(network) - prediction(network), inf);
ok = correction <= max(0.001, 0.75*predicted_change);
end

function [V, x, J, ok, order] = smooth_warm_pf(model, lam, x, mpopt, reuse_order, order)
% Fixed-loading Newton with the extended Q-V equations. A common sparse
% ordering can be reused across all trial loadings in this solve.
V = [];
J = [];
ok = false;
if any(~isfinite(x)) || any(x(model.idx.vm) <= 0)
    return;
end
[f, J, ~, ~, V] = eval_smooth_pf_model(model, x, lam);
for it = 0:mpopt.pf.nr.max_it
    residual = norm(f, inf);
    ok = residual < mpopt.pf.tol;
    if ok || ~isfinite(residual) || it == mpopt.pf.nr.max_it
        return;
    end
    if reuse_order
        [dx, order] = ordered_pf_step(J, f, order);
    else
        dx = J \ (-f);
    end
    if any(~isfinite(dx)), return; end
    alpha = 1;
    accepted = false;
    for ls = 1:16
        xt = x + alpha*dx;
        if all(xt(model.idx.vm) >= 0.1 & xt(model.idx.vm) <= 2)
            ft = eval_smooth_pf_model(model, xt, lam);
            if norm(ft, inf) <= (1 - 1e-4*alpha)*residual
                accepted = true;
                break;
            end
        end
        alpha = alpha/2;
    end
    if ~accepted, return; end
    x = xt;
    [f, J, ~, ~, V] = eval_smooth_pf_model(model, x, lam);
end
end

function [V, ok, order] = warm_pf(Ybus, S, V, ref, pv, pq, pvpq, ...
    mpopt, reuse_order, order, zero_dS)
% The base PF uses MATPOWER directly. The ramp/bisection already assumes
% constant injections, so its Jacobian needs no load-derivative correction.
if ~reuse_order
    [V, ok] = newtonpf(Ybus, @(Vm) constant_injection(S, zero_dS), ...
        V, ref, pv, pq, mpopt);
    return;
end
na = numel(pvpq);
for it = 0:mpopt.pf.nr.max_it
    mis = V .* conj(Ybus * V) - S;
    f = [real(mis(pvpq)); imag(mis(pq))];
    ok = norm(f, inf) < mpopt.pf.tol;
    if ok || it == mpopt.pf.nr.max_it
        return;
    end
    J = pf_jacobian(Ybus, V, pv, pq);
    [dx, order] = ordered_pf_step(J, f, order);
    va = angle(V);
    vm = abs(V);
    va(pvpq) = va(pvpq) + dx(1:na);
    vm(pq) = vm(pq) + dx(na+1:end);
    % A nonpositive magnitude leaves the positive-polar warm-start branch.
    % Let the outer bracket retry from its last converged voltage.
    if any(vm(pq) <= 0) || any(~isfinite(dx))
        ok = false;
        return;
    end
    V = vm .* exp(1j * va);
end
end

function [dx, order] = ordered_pf_step(J, f, order)
if isempty(order), order = amd(J); end
% Row pivots and numeric factors still belong to the current Jacobian.
[L, U, pivot] = lu(J(order,order), 1.0, 'vector');
dx = zeros(size(f));
dx(order) = U \ (L \ (-f(order(pivot))));
end

function [S, dS] = constant_injection(S, dS)
% MATLAB anonymous callbacks forward either one or two requested outputs.
end

function [Sgen0, dSgen, Sload0, dSload] = split_loading_direction( ...
    busb, bust, genb, gent, nb, baseMVA)
%SPLIT_LOADING_DIRECTION  Bus-level generation/load increments in p.u.
[~,~,~,~,~,~,PD,QD] = idx_bus;
[GEN_BUS,PG,QG,~,~,~,~,GEN_STATUS] = idx_gen;

Sload0 = (busb(:, PD) + 1j * busb(:, QD)) / baseMVA;
Sloadt = (bust(:, PD) + 1j * bust(:, QD)) / baseMVA;
dSload = Sloadt - Sload0;

Sgen0 = zeros(nb, 1);
Sgent = zeros(nb, 1);
onb = find(genb(:, GEN_STATUS) > 0);
for k = 1:numel(onb)
    gi = onb(k);
    bidx = genb(gi, GEN_BUS);
    Sgen0(bidx) = Sgen0(bidx) + (genb(gi, PG) + 1j * genb(gi, QG)) / baseMVA;
    Sgent(bidx) = Sgent(bidx) + (gent(gi, PG) + 1j * gent(gi, QG)) / baseMVA;
end
dSgen = Sgent - Sgen0;
end


function [crit, w] = nash_stationarity_metric(J, n_inv)
%NASH_STATIONARITY_METRIC  Cheap Nash/KKT criticality proxy for warm start.
%   The all-active Nash/EFM reduction uses J(x)'w = 0.  Near the nose, inverse
%   iteration on J' yields a multiplier/null-vector candidate; the normalized
%   stationarity residual is a continuous seed-quality metric.
JT = J.';
n = size(J, 1);
w = ones(n, 1);
JT_factor = decomposition(JT, 'lu');
for ip = 1:n_inv
    w = JT_factor \ w;
    w = w / max(norm(w, inf), eps);
end
crit = norm(JT * w, inf) / max(1, norm(w, inf));
end


function [support_inf_err, support_spread, worst_row, lambda_support_min, zero_eq_inf] = ...
    nash_support_metrics(Ybus, V, lam, Sgen0, dSgen, Sload0, dSload, ...
    pvpq, pq, G_support)   
%NASH_SUPPORT_METRICS  Row-wise support diagnostics at a candidate seed.
%   h_i = -T_i/G_i should equal lambda for all retained positive-demand rows at
%   the all-active interpreted equilibrium.  These diagnostics are not used as
%   hard feasibility tests, but quantify the value of the Nash/EFM warm start.
Sgen = Sgen0 + lam * dSgen;
Tfull = V .* conj(Ybus * V) - Sgen + Sload0;
T = [real(Tfull(pvpq)); imag(Tfull(pq))];

[support_inf_err, support_spread, worst_row, lambda_support_min, zero_eq_inf] = ...
    row_support_diagnostics(T, G_support, lam, abs(G_support) > 1e-12);
end

function [err, spread, worst, cap, zero] = model_support_metrics(model, smooth, V, lam, f)
if smooth
    G = model.G_support;
    [err, spread, worst, cap, zero] = row_support_diagnostics( ...
        f - lam*G, G, lam, G > 1e-12);
else
    [err, spread, worst, cap, zero] = nash_support_metrics( ...
        model.Ybus, V, lam, model.Sgen0, model.dSgen, model.Sload0, model.dSload, ...
        model.pvpq, model.pq, model.G_support);
end
end

function [support_inf_err, support_spread, worst_row, lambda_support_min, zero_eq_inf] = ...
    row_support_diagnostics(T, G_support, lam, direction_rows)
valid = isfinite(G_support) & direction_rows;
zero_dir = isfinite(G_support) & abs(G_support) <= 1e-12;
h = nan(size(T));
h(valid) = -T(valid) ./ G_support(valid);

if any(valid)
    support_inf_err = max(abs(h(valid) - lam));
    lambda_support_min = min(h(valid));
    support_spread = max(h(valid)) - min(h(valid));
    [~, local_idx] = min(h(valid));
    valid_idx = find(valid);
    worst_row = valid_idx(local_idx);
else
    support_inf_err = nan;
    lambda_support_min = nan;
    support_spread = nan;
    worst_row = nan;
end
if any(zero_dir)
    zero_eq_inf = max(abs(T(zero_dir)));
else
    zero_eq_inf = 0;
end
end
