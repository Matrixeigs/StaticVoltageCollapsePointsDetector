function report = verify_q_validation(filename)
%VERIFY_Q_VALIDATION Regression checks on a full default Q-limited run.
if nargin==0
    filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','opf_dm_compare.mat');
end
d=load(filename,'out');
r=d.out.maintex.rows;
names={r.case_name};
assert(numel(unique(names))==15 && numel(r)==15,'Expected 15 distinct systems.');
sp=strcmp(names,'case2736sp');
six=strcmp(names,'case6468rte');
assert(nnz(sp)==1 && nnz(six)==1,'Missing SP-2736 or RTE-6468.');
assert(all([r.direct_converged] & [r.opfdm_converged]), ...
    'Direct and OPF must both converge on all 15 systems.');
% SP-2736 can exhaust all CPF retries. Never use a failed CPF as a reference.
assert(all([r(~sp).cpf_converged]),'Unexpected Q-limited CPF failure.');
if ~r(sp).cpf_converged
    assert(strcmp(r(sp).cpf_bif_type,'FAILED') && ~isempty(r(sp).cpf_attempts) && ...
        isnan(r(sp).lambda_cpf) && isnan(r(sp).speedup_direct_vs_cpf) && ...
        isnan(r(sp).speedup_opfdm_vs_cpf),'Invalid SP-2736 CPF failure record.');
end
assert(all([r.direct_residual_inf]<1e-8) && all([r.pf_err_opfdm]<1e-6));
assert(all([r.eps_final_opfdm]<=1e-8 & [r.scaled_comp_opfdm]<=1.01e-8));
assert(all([r.control_err_opfdm]<1e-6));
assert(all(isfinite([r.lambda_direct_hard])) && all(ismember({r.direct_bif_type},{'LIB','SNB'})));
assert(all([r.time_cpf]>0 & [r.time_opfdm]>0 & [r.time_direct]>0));
% Check the shared retry policy without prescribing a winner for any case.
assert(all([r.direct_lambda0_start]==1),'All cases must request the same first loading target.');
for k=1:numel(r)
    attempts=r(k).direct_lambda0_attempts;
    targets=[attempts.target];
    assert(~isempty(targets) && targets(1)==r(k).direct_lambda0_start && ...
        targets(end)==r(k).direct_lambda0 && all(targets>0) && all(diff(targets)<0), ...
        'Invalid loading-target history for %s.',names{k});
    assert(~any([attempts(1:end-1).converged]) && ...
        (attempts(end).converged || r(k).direct_gamma_fallback), ...
        'Unexpected restart or missing success for %s.',names{k});
    if ~r(k).direct_gamma_fallback
        assert(r(k).iter_direct==sum([attempts.n_updates]) && ...
            r(k).direct_pf_attempts==sum([attempts.pf_attempts]), ...
            'Incomplete Direct effort counts for %s.',names{k});
    end
end
assert(r(sp).direct_event_q_fraction==0.03 && all([r(~sp).direct_event_q_fraction]==0.02));
assert(strcmp(r(sp).direct_bif_type,'SNB') && ...
    abs(r(sp).lambda_opfdm-r(sp).lambda_direct_hard)<1e-5, ...
    'SP-2736 must yield a verified hard SNB consistent with OPF.');
for name={'case3375wp','case6468rte'}
    a=r(strcmp(names,name{1}));
    assert(strcmp(a.direct_bif_type,'LIB') && a.direct_beta<0 && a.direct_a>0 && a.direct_bus>0);
end
for name={'case8387pegase','case13659pegase'}
    a=r(strcmp(names,name{1}));
    assert(strcmp(a.direct_bif_type,'SNB'));
end
assert(abs(a.lambda_opfdm-a.lambda_direct_hard)<1e-5, ...
    'PEGASE-13659 OPF differs from the independently corrected hard fold.');
report=d.out.maintex.summary;
end
