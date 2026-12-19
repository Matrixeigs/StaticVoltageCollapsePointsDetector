function [lambda_D, V_opt] = gen_player_best_response(lambda_G, ...
    mpcbase, mpctarget, mpopt_cpf)
%GEN_PLAYER_BEST_RESPONSE  Legacy response-side support map via inner CPF.
%
%   Solves the response-side support problem at fixed lambda_G:
%
%       max_{x in X}  min_i h_i(x, lambda_G)
%
%   At the optimum x*, all constraints are simultaneously active:
%
%       T_i(x*, lambda_G) + lambda_D* . G_i = 0      for all i
%
%   which is exactly the power-flow equation with generation fixed at
%   S_gen(lambda_G) and load scaled by lambda_D*:
%
%       V . conj(Y V) = S_gen(lambda_G) + S_load_base + lambda_D* . dS_load
%
%   The maximum feasible lambda_D* equals the loadability limit of the
%   system with generation frozen at lambda_G.  This is a standard CPF
%   problem (predictor-corrector continuation), orders of magnitude faster
%   than solving the inner min-max as a general NLP via fminimax.
%
%   Inputs:
%     lambda_G   - candidate generation/network response factor (scalar)
%     mpcbase    - MATPOWER case at base operating point
%     mpctarget  - MATPOWER case at target (defines load+gen direction)
%     mpopt_cpf  - mpoption struct with cpf.* fields configured
%
%   Outputs:
%     lambda_D   - maximum imposed demand stress supportable with the
%                  response factor fixed at lambda_G
%     V_opt      - complex voltage vector at the inner optimum

define_constants;

%% ---- Inner CPF: load increases from lambda_G with gen fixed -----------
%   Setup so the CPF parameter delta represents *additional* load scaling
%   beyond lambda_G (in the same dS_load direction).  Then
%       load(delta) = load_b + (lambda_G + delta) * dS_load
%   Base case (delta = 0) is the on-diagonal point load = gen = lambda_G,
%   which has a well-defined PF solution below the nose.  Target case is
%   one full step further (delta = 1).  CPF traces from delta=0 upward
%   along this ray and returns max delta = lambda_D - lambda_G.
gen_fix = mpcbase.gen(:, [PG QG]) + ...
    lambda_G * (mpctarget.gen(:, [PG QG]) - mpcbase.gen(:, [PG QG]));
dPD     = mpctarget.bus(:, [PD QD]) - mpcbase.bus(:, [PD QD]);

mpcb_in = mpcbase;
mpcb_in.gen(:, [PG QG]) = gen_fix;
mpcb_in.bus(:, [PD QD]) = mpcbase.bus(:, [PD QD]) + lambda_G * dPD;

mpct_in = mpcbase;
mpct_in.gen(:, [PG QG]) = gen_fix;
mpct_in.bus(:, [PD QD]) = mpcbase.bus(:, [PD QD]) + (lambda_G + 1) * dPD;

%% ---- Run inner CPF (predictor-corrector) -------------------------------
cpf_res = runcpf(mpcb_in, mpct_in, mpopt_cpf);

if isfield(cpf_res, 'cpf')
    cpfs = cpf_res.cpf;
    if isfield(cpfs, 'max_lam') && ~isempty(cpfs.max_lam)
        delta_max = cpfs.max_lam;
    elseif isfield(cpfs, 'lam') && ~isempty(cpfs.lam)
        delta_max = max(cpfs.lam);
    elseif isfield(cpfs, 'lam_hat') && ~isempty(cpfs.lam_hat)
        delta_max = max(cpfs.lam_hat);
    else
        delta_max = 0;
    end
    lambda_D = lambda_G + delta_max;
else
    lambda_D = lambda_G;
end
V_opt = cpf_res.bus(:, VM) .* exp(1j * pi/180 * cpf_res.bus(:, VA));
end
