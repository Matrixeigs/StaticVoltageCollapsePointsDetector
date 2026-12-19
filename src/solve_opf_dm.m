function res = solve_opf_dm(mpcb, mpct, mpopt, opts)
%SOLVE_OPF_DM  OPF-based Direct Method (OPF-DM) with complementarity constraints.
%   Model 
%     max  lambda
%     s.t. G(delta, V_L, Q_G, V_G, lambda) = 0              
%          (Q_Gk - Q_Gk_min) * V_ak = 0   (relaxed <= eps)   
%          (Q_Gk_max - Q_Gk) * V_bk = 0   (relaxed <= eps)   
%          V_Gk = V_Gko + V_ak - V_bk                        
%          Q_Gk_min <= Q_Gk <= Q_Gk_max                     
%          V_ak >= 0,  V_bk >= 0                             

if nargin < 3 || isempty(mpopt)
    mpopt = mpoption('out.all', 0, 'verbose', 0, ...
        'pf.enforce_q_lims', 1, 'cpf.enforce_q_lims', 1);
end
if nargin < 4 || isempty(opts)
    opts = struct();
end

if ~isfield(opts, 'solver'),          opts.solver          = 'mips'; end
if ~isfield(opts, 'verbose'),         opts.verbose         = 0; end
if ~isfield(opts, 'tol'),             opts.tol             = 1e-7; end
if ~isfield(opts, 'vm_min'),          opts.vm_min          = 0.05; end
if ~isfield(opts, 'vm_max'),          opts.vm_max          = 2.00; end
if ~isfield(opts, 'lam_max'),         opts.lam_max         = 100.0; end
if ~isfield(opts, 'qlim_inf_thresh'), opts.qlim_inf_thresh = 1e4; end
if ~isfield(opts, 'max_it'),          opts.max_it          = 200; end
if ~isfield(opts, 'eps_sched'),       opts.eps_sched       = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]; end

t_start = tic;
[~, ~, ~, ~, BUS_I, ~, ~, QD, ~, ~, ~, VM, VA] = idx_bus;
[GEN_BUS, ~, ~, QMAX, QMIN, VG, ~, GEN_STATUS] = idx_gen;

%% Convert to internal MATPOWER indexing & build admittance matrix
mpcb_raw = loadcase(mpcb);
mpct_raw = loadcase(mpct);
mpcb_i   = ext2int(mpcb_raw);
mpct_i   = ext2int(mpct_raw);

baseMVA = mpcb_i.baseMVA;
busb    = mpcb_i.bus;
genb    = mpcb_i.gen;
branchb = mpcb_i.branch;
bust    = mpct_i.bus;
gent    = mpct_i.gen;

[Ybus, ~, ~] = makeYbus(baseMVA, busb, branchb);
[ref, pv, pq] = bustypes(busb, genb);

nb      = size(busb, 1);
non_ref = [pv(:); pq(:)];
n_nr    = numel(non_ref);

%% Aggregate online generators per voltage-controlled bus (REF + PV)
vc_raw   = [ref(:); pv(:)];
n_vc_raw = numel(vc_raw);
on_gen   = find(genb(:, GEN_STATUS) > 0);

Qmax_raw = zeros(n_vc_raw, 1);
Qmin_raw = zeros(n_vc_raw, 1);
Vset_raw = zeros(n_vc_raw, 1);

for k = 1:n_vc_raw
    b = vc_raw(k);
    g_idx = on_gen(genb(on_gen, GEN_BUS) == b);
    if isempty(g_idx)
        Qmax_raw(k) =  inf;
        Qmin_raw(k) = -inf;
        Vset_raw(k) = busb(b, VM);
    else
        Qmax_raw(k) = sum(genb(g_idx, QMAX)) / baseMVA;
        Qmin_raw(k) = sum(genb(g_idx, QMIN)) / baseMVA;
        if Qmax_raw(k) < Qmin_raw(k)
            tmp = Qmax_raw(k);
            Qmax_raw(k) = Qmin_raw(k);
            Qmin_raw(k) = tmp;
        end
        vg = genb(g_idx(end), VG);
        if vg > 0
            Vset_raw(k) = vg;
        else
            Vset_raw(k) = busb(b, VM);
        end
    end
end

% Handle zero-range Q limits (Qmax == Qmin)
deg_buses   = zeros(0, 1);
Q_deg_fixed = zeros(0, 1);
keep_vc     = true(n_vc_raw, 1);
for k = 1:n_vc_raw
    if abs(Qmax_raw(k) - Qmin_raw(k)) <= 1e-9
        if ismember(vc_raw(k), ref) && abs(Qmax_raw(k)) <= 1e-9
            Qmax_raw(k) =  inf;
            Qmin_raw(k) = -inf;
        else
            keep_vc(k) = false;
            deg_buses(end+1, 1)   = vc_raw(k); %#ok<AGROW>
            Q_deg_fixed(end+1, 1) = 0.5 * (Qmax_raw(k) + Qmin_raw(k)); %#ok<AGROW>
        end
    end
end

vc_buses = vc_raw(keep_vc);
V_Go     = Vset_raw(keep_vc);
Q_Gmax   = Qmax_raw(keep_vc);
Q_Gmin   = Qmin_raw(keep_vc);
n_vc     = numel(vc_buses);

has_qmin = isfinite(Q_Gmin) & (Q_Gmin > -opts.qlim_inf_thresh);
has_qmax = isfinite(Q_Gmax) & (Q_Gmax <  opts.qlim_inf_thresh);
idx_a    = find(has_qmin);
idx_b    = find(has_qmax);
n_a      = numel(idx_a);
n_b      = numel(idx_b);

% Scaling factors to keep complementarity Jacobian well-conditioned
s_a = max(1.0, abs(Q_Gmin(idx_a)));
s_b = max(1.0, abs(Q_Gmax(idx_b)));

Cvc = sparse(vc_buses, (1:n_vc)', ones(n_vc, 1), nb, n_vc);

%% Base & target net injections (matching MATPOWER CPF loading path)
mpopt_base = mpoption(mpopt, 'verbose', 0, 'out.all', 0);
Sb = makeSbus(baseMVA, busb, genb, mpopt_base, ones(nb, 1));
St = makeSbus(baseMVA, bust, gent, mpopt_base, ones(nb, 1));

P_net0 = real(Sb);
dP_net = real(St - Sb);

Q_fixed0 = imag(Sb);
dQ_fixed = imag(St - Sb);
Q_fixed0(vc_buses) = -busb(vc_buses, QD) / baseMVA;
dQ_fixed(vc_buses) = -(bust(vc_buses, QD) - busb(vc_buses, QD)) / baseMVA;
if ~isempty(deg_buses)
    Q_fixed0(deg_buses) = Q_deg_fixed - busb(deg_buses, QD) / baseMVA;
    dQ_fixed(deg_buses) = -(bust(deg_buses, QD) - busb(deg_buses, QD)) / baseMVA;
end

%% Initial operating point from base power flow (Avalos 2009 Sec. V-A)
pf0 = runpf(mpcb_i, mpoption(mpopt_base, 'pf.enforce_q_lims', 1));
if ~pf0.success
    pf0 = runpf(mpcb_i, mpoption(mpopt_base, 'pf.enforce_q_lims', 0));
end

Va0 = pf0.bus(:, VA) * (pi / 180);
Vm0 = pf0.bus(:, VM);
Vc0 = Vm0 .* exp(1j * Va0);
S0  = Vc0 .* conj(Ybus * Vc0);
QG0 = min(max(imag(S0(vc_buses)) - Q_fixed0(vc_buses), Q_Gmin), Q_Gmax);
Va_base = Va0;

%% Decision variables, linear constraints Eq. (15d), and bounds (15e)-(15f)
% x = [Va(non_ref); Vm(1:nb); QG(1:n_vc); lam; Va_aux(1:n_a); Vb_aux(1:n_b)]
i_va    = 1 : n_nr;
i_vm    = n_nr + (1 : nb);
i_qg    = n_nr + nb + (1 : n_vc);
i_lam   = n_nr + nb + n_vc + 1;
nx_core = i_lam;
i_vaa   = nx_core + (1 : n_a);
i_vba   = nx_core + n_a + (1 : n_b);
n_comp  = n_a + n_b;
nx      = nx_core + n_comp;

x0 = zeros(nx, 1);
x0(i_va)  = Va0(non_ref);
x0(i_vm)  = Vm0;
x0(i_qg)  = QG0;
x0(i_lam) = 0.0;
if n_a > 0, x0(i_vaa) = max(0.0, Vm0(vc_buses(idx_a)) - V_Go(idx_a)); end
if n_b > 0, x0(i_vba) = max(0.0, V_Go(idx_b) - Vm0(vc_buses(idx_b))); end

vm_lo = min(opts.vm_min, 0.5 * min(Vm0));
vm_hi = max(opts.vm_max, 1.5 * max(Vm0));

xmin = -inf(nx, 1);
xmax =  inf(nx, 1);
xmin(i_va)  = Va0(non_ref) - 2*pi;
xmax(i_va)  = Va0(non_ref) + 2*pi;
xmin(i_vm)  = vm_lo;
xmax(i_vm)  = vm_hi;
xmin(i_qg)  = Q_Gmin;
xmax(i_qg)  = Q_Gmax;
if isfield(opts,'remove_sentinel_bounds') && opts.remove_sentinel_bounds
    % A large dummy Q slack can mask feasibility errors in MIPS.
    xmin(i_qg(~has_qmin)) = -inf;
    xmax(i_qg(~has_qmax)) = inf;
end
xmin(i_lam) = 0.0;
xmax(i_lam) = opts.lam_max;
if n_a > 0, xmin(i_vaa) = 0.0; xmax(i_vaa) = vm_hi; end
if n_b > 0, xmin(i_vba) = 0.0; xmax(i_vba) = vm_hi; end

% Eq. (15d): V_m(vc) - V_a + V_b = V_Go
r_A = [(1:n_vc)'; idx_a(:); idx_b(:)];
c_A = [reshape(i_vm(vc_buses), [], 1); i_vaa(:); i_vba(:)];
v_A = [ones(n_vc, 1); -ones(n_a, 1); ones(n_b, 1)];
A_lin = sparse(r_A, c_A, v_A, n_vc, nx);
l_lin = V_Go;
u_lin = V_Go;

%% Scholtes complementarity homotopy solve via sparse interior-point (MIPS)
f_fcn = @(x) obj_fcn(x, i_lam, nx);
if n_comp > 0
    eps_list = opts.eps_sched;
else
    eps_list = 0.0;
end

x_best      = x0;
lam_best    = struct();
eflag_best  = 0;
eps_best    = inf;
total_iters = 0;

w1 = warning('off', 'MATLAB:nearlySingularMatrix');
w2 = warning('off', 'MATLAB:singularMatrix');
c1 = onCleanup(@() warning(w1)); %#ok<NASGU>
c2 = onCleanup(@() warning(w2)); %#ok<NASGU>

n_stages = numel(eps_list);
for s = 1:n_stages
    eps_c    = eps_list(s);
    gh_fcn   = @(x) constr_fcn(x, eps_c);
    hess_fcn = @(x, lam, cost_mult) lag_hess_fcn(x, lam);

    x_start = x_best;

    switch lower(opts.solver)
        case 'mips'
            if s < n_stages
                tol_s = max(opts.tol, 1e-6);
            else
                tol_s = opts.tol;
            end
            mopt = struct();
            mopt.verbose      = opts.verbose;
            mopt.feastol      = tol_s;
            mopt.gradtol      = tol_s;
            mopt.comptol      = tol_s;
            mopt.costtol      = tol_s;
            mopt.max_it       = opts.max_it;
            mopt.step_control = 1;
            if isfield(opts,'step_control'), mopt.step_control = opts.step_control; end
            mopt.z0           = 1.0;
            if isfield(opts,'cost_mult'), mopt.cost_mult = opts.cost_mult; end
            mopt.mu_threshold = 0;

            [x_sol, ~, eflag, output_s, lam_s] = ...
                mips(f_fcn, x_start, A_lin, l_lin, u_lin, xmin, xmax, gh_fcn, hess_fcn, mopt);
            if isfield(output_s, 'iterations')
                total_iters = total_iters + output_s.iterations;
            end

            if eflag > 0
                x_best     = x_sol;
                lam_best   = lam_s;
                eflag_best = eflag;
                eps_best   = eps_c;
            elseif mopt.step_control
                mopt.step_control = 0;
                [x_sol2, ~, eflag2, output_s2, lam_s2] = ...
                    mips(f_fcn, x_start, A_lin, l_lin, u_lin, xmin, xmax, gh_fcn, hess_fcn, mopt);
                if isfield(output_s2, 'iterations')
                    total_iters = total_iters + output_s2.iterations;
                end
                if eflag2 > 0
                    x_best     = x_sol2;
                    lam_best   = lam_s2;
                    eflag_best = eflag2;
                    eps_best   = eps_c;
                end
            end

        otherwise
            error('solve_opf_dm:InvalidSolver', 'Unknown solver "%s".', opts.solver);
    end
end

elapsed = toc(t_start);

%% Unpack solution, residuals, KKT multipliers, and LIB/SNB classification
Va_c = Va_base;
Va_c(non_ref) = x_best(i_va);
Vm_c  = x_best(i_vm);
V_c   = Vm_c .* exp(1j * Va_c);
QG_c  = x_best(i_qg);
lam_c = x_best(i_lam);

Va_aux = zeros(n_vc, 1);
Vb_aux = zeros(n_vc, 1);
if n_a > 0, Va_aux(idx_a) = x_best(i_vaa); end
if n_b > 0, Vb_aux(idx_b) = x_best(i_vba); end

[h_chk, g_chk] = constr_fcn(x_best, 0.0);
pf_err = norm(g_chk, inf);
if n_comp > 0
    comp_terms = zeros(n_comp, 1);
    if n_a > 0, comp_terms(1:n_a) = abs((QG_c(idx_a) - Q_Gmin(idx_a)) .* Va_aux(idx_a)); end
    if n_b > 0, comp_terms(n_a + (1:n_b)) = abs((Q_Gmax(idx_b) - QG_c(idx_b)) .* Vb_aux(idx_b)); end
    comp_err = max(comp_terms);
else
    comp_err = 0.0;
end

% Extract KKT sensitivities 
mu_Qmax = zeros(n_vc, 1);
mu_Qmin = zeros(n_vc, 1);
mu_Vgo  = zeros(n_vc, 1);
if isfield(lam_best, 'upper') && numel(lam_best.upper) == nx
    mu_Qmax = lam_best.upper(i_qg);
    mu_Qmin = lam_best.lower(i_qg);
    if isfield(lam_best, 'ineqnonlin') && numel(lam_best.ineqnonlin) == n_comp
        mu_ha = lam_best.ineqnonlin(1:n_a);
        mu_hb = lam_best.ineqnonlin(n_a + (1:n_b));
        if n_a > 0, mu_Qmin(idx_a) = mu_Qmin(idx_a) - (Va_aux(idx_a) ./ s_a) .* mu_ha; end
        if n_b > 0, mu_Qmax(idx_b) = mu_Qmax(idx_b) - (Vb_aux(idx_b) ./ s_b) .* mu_hb; end
    end
end
if isfield(lam_best, 'mu_u') && numel(lam_best.mu_u) == n_vc
    mu_Vgo = lam_best.mu_u - lam_best.mu_l;
end

% Classify LISB (LIB) vs SNB via Theorem 1 & 2 
dVG = V_Go - Vm_c(vc_buses);
[dVG_sorted, qlim_order] = sort(dVG, 'descend');

tol_act = 1e-4;
tol_mu  = 1e-6;
at_qmax = has_qmax & (abs(QG_c - Q_Gmax) < tol_act);
at_qmin = has_qmin & (abs(QG_c - Q_Gmin) < tol_act);
at_qlim = at_qmax | at_qmin;
at_vset = abs(Vm_c(vc_buses) - V_Go) < tol_act;

has_dual = isfield(lam_best, 'upper') && ~isempty(lam_best.upper);
if has_dual
    lisb_mask = at_vset & ((at_qmax & (mu_Qmax > tol_mu)) | (at_qmin & (mu_Qmin > tol_mu)));
else
    lisb_mask = at_vset & at_qlim;
end
lisb_idx = find(lisb_mask);
lidb_idx = find(at_qlim & ~at_vset);
pv_idx   = find(~at_qlim & at_vset);

% Pre-limit Jacobian singularity verification (guards borderline SNB)
is_snb_jac = false;
if ~isempty(lisb_idx)
    pv_pre = vc_buses(at_vset);
    pq_pre = setdiff((1:nb)', pv_pre);
    [dS0_Va, dS0_Vm] = dSbus_dV(Ybus, Vc0);
    [dSc_Va, dSc_Vm] = dSbus_dV(Ybus, V_c);
    J0_pre = [real(dS0_Va(non_ref, non_ref)), real(dS0_Vm(non_ref, pq_pre));
              imag(dS0_Va(pq_pre,  non_ref)), imag(dS0_Vm(pq_pre,  pq_pre))];
    Jc_pre = [real(dSc_Va(non_ref, non_ref)), real(dSc_Vm(non_ref, pq_pre));
              imag(dSc_Va(pq_pre,  non_ref)), imag(dSc_Vm(pq_pre,  pq_pre))];
    c0 = condest(J0_pre);
    cc = condest(Jc_pre);
    if ~isfinite(cc) || cc > max(1e8, 1e3 * c0)
        is_snb_jac = true;
    end
end

if ~isempty(lisb_idx) && ~is_snb_jac
    bif_type = 'LIB';
    sens_lisb = max(mu_Qmax(lisb_idx), mu_Qmin(lisb_idx));
    [~, i_crit] = max(sens_lisb);
    critical_bus_int = vc_buses(lisb_idx(i_crit));
    critical_bus_ext = map_i2e_bus(critical_bus_int);
else
    bif_type = 'SNB';
    lisb_idx = zeros(0, 1);
    critical_bus_int = 0;
    critical_bus_ext = 0;
end

%% Output struct
res = struct();
res.scaled_comp_err = max([0;abs(h_chk)]);
res.control_err = norm(A_lin*x_best-l_lin,inf);
res.bound_err = max([0;xmin-x_best;x_best-xmax]);
res.success = eflag_best > 0 && eps_best == eps_list(end) && ...
    max([pf_err,res.control_err,res.bound_err]) < max(1e-6,10*opts.tol) && ...
    res.scaled_comp_err <= eps_best + max(1e-10,0.01*eps_best);
res.eflag            = eflag_best;
res.eps_final        = eps_best;
res.solver           = lower(opts.solver);
res.iterations       = total_iters;
res.elapsed          = elapsed;
res.lam_c            = lam_c;
res.V_c              = V_c;
res.Vm_c             = Vm_c;
res.Va_c             = Va_c;
res.QG_c             = QG_c;
res.Va_aux           = Va_aux;
res.Vb_aux           = Vb_aux;
res.pf_err           = pf_err;
res.comp_err         = comp_err;
res.mu_Qmax          = mu_Qmax;
res.mu_Qmin          = mu_Qmin;
res.mu_Vgo           = mu_Vgo;
res.bif_type         = bif_type;
res.critical_bus_int = critical_bus_int;
res.critical_bus_ext = critical_bus_ext;
res.n_lisb           = numel(lisb_idx);
res.n_lidb           = numel(lidb_idx);
res.n_pv_active      = numel(pv_idx);
res.n_qmax_active    = nnz(at_qmax);
res.n_qmin_active    = nnz(at_qmin);
res.dVG              = dVG;
res.dVG_sorted       = dVG_sorted;
res.qlim_order       = qlim_order;

%% ===================== Nested Callback Functions =====================

    function ext_ids = map_i2e_bus(int_ids)
        if isempty(int_ids)
            ext_ids = zeros(0, 1);
            return;
        end
        if isfield(mpcb_i, 'order') && isfield(mpcb_i.order, 'bus') && ...
                isfield(mpcb_i.order.bus, 'i2e')
            ext_ids = mpcb_i.order.bus.i2e(int_ids);
        else
            ext_ids = mpcb_raw.bus(int_ids, BUS_I);
        end
        ext_ids = ext_ids(:);
    end

    function [f, df, d2f] = obj_fcn(x, idx_l, n_var)
        f = -x(idx_l);
        if nargout > 1
            df = zeros(n_var, 1);
            df(idx_l) = -1.0;
        end
        if nargout > 2
            d2f = sparse(n_var, n_var);
        end
    end

    function [h, g, dh, dg] = constr_fcn(x, eps_c)
        Va_ = Va_base;
        Va_(non_ref) = x(i_va);
        Vm_  = x(i_vm);
        QG_  = x(i_qg);
        lam_ = x(i_lam);

        V_ = Vm_ .* exp(1j * Va_);
        S_ = V_ .* conj(Ybus * V_);

        gP = real(S_(non_ref)) - (P_net0(non_ref) + lam_ * dP_net(non_ref));
        gQ = imag(S_) - Cvc * QG_ - (Q_fixed0 + lam_ * dQ_fixed);
        g  = [gP; gQ];

        if n_comp > 0
            Vaa_ = x(i_vaa);
            Vba_ = x(i_vba);
            ha = ((QG_(idx_a) - Q_Gmin(idx_a)) .* Vaa_) ./ s_a - eps_c;
            hb = ((Q_Gmax(idx_b) - QG_(idx_b)) .* Vba_) ./ s_b - eps_c;
            h  = [ha; hb];
        else
            h = zeros(0, 1);
        end

        if nargout > 2
            [dS_dVa, dS_dVm] = dSbus_dV(Ybus, V_);
            Jg = [real(dS_dVa(non_ref, non_ref)), real(dS_dVm(non_ref, :)), ...
                    sparse(n_nr, n_vc), -dP_net(non_ref), sparse(n_nr, n_comp);
                  imag(dS_dVa(:, non_ref)),       imag(dS_dVm), ...
                    -Cvc,               -dQ_fixed,        sparse(nb,   n_comp)];
            dg = Jg';

            if n_comp > 0
                Vaa_ = x(i_vaa);
                Vba_ = x(i_vba);
                r_h = [(1:n_a)'; (1:n_a)'; n_a + (1:n_b)'; n_a + (1:n_b)'];
                c_h = [reshape(i_qg(idx_a), [], 1); i_vaa(:); ...
                       reshape(i_qg(idx_b), [], 1); i_vba(:)];
                v_h = [ Vaa_ ./ s_a; (QG_(idx_a) - Q_Gmin(idx_a)) ./ s_a; ...
                       -Vba_ ./ s_b; (Q_Gmax(idx_b) - QG_(idx_b)) ./ s_b];
                Jh  = sparse(r_h, c_h, v_h, n_comp, nx);
                dh  = Jh';
            else
                dh = sparse(nx, 0);
            end
        end
    end

    function Lxx = lag_hess_fcn(x, lam_struct)
        Va_ = Va_base;
        Va_(non_ref) = x(i_va);
        Vm_ = x(i_vm);
        V_  = Vm_ .* exp(1j * Va_);

        lam_eq = lam_struct.eqnonlin;
        lam_P_full = zeros(nb, 1);
        lam_P_full(non_ref) = lam_eq(1:n_nr);
        lam_Q_full = lam_eq(n_nr + (1:nb));

        [Paa, Pav, Pva, Pvv] = d2Sbus_dV2(Ybus, V_, lam_P_full);
        [Qaa, Qav, Qva, Qvv] = d2Sbus_dV2(Ybus, V_, lam_Q_full);

        Haa = real(Paa) + imag(Qaa);
        Hav = real(Pav) + imag(Qav);
        Hva = real(Pva) + imag(Qva);
        Hvv = real(Pvv) + imag(Qvv);

        H_pf   = [Haa(non_ref, non_ref), Hav(non_ref, :);
                  Hva(:, non_ref),       Hvv];
        n_rest = nx - (n_nr + nb);
        Lxx    = blkdiag(H_pf, sparse(n_rest, n_rest));

        if n_comp > 0 && ~isempty(lam_struct.ineqnonlin)
            mu_h  = lam_struct.ineqnonlin;
            mu_ha = mu_h(1:n_a);
            mu_hb = mu_h(n_a + (1:n_b));
            r_hc  = [reshape(i_qg(idx_a), [], 1); i_vaa(:); ...
                     reshape(i_qg(idx_b), [], 1); i_vba(:)];
            c_hc  = [i_vaa(:); reshape(i_qg(idx_a), [], 1); ...
                     i_vba(:); reshape(i_qg(idx_b), [], 1)];
            v_hc  = [ mu_ha ./ s_a;  mu_ha ./ s_a; ...
                     -mu_hb ./ s_b; -mu_hb ./ s_b];
            Lxx   = Lxx + sparse(r_hc, c_hc, v_hc, nx, nx);
        end
    end
end

