function event = classify_smooth_fold(model, x, lambda, w, opts)
%CLASSIFY_SMOOTH_FOLD Recover a nearby hard-control LIB or fixed-mode SNB.
%   EVENT = CLASSIFY_SMOOTH_FOLD(MODEL,X,LAMBDA,W,OPTS) uses the expanded
%   state [Va(nonref); Vm(vm_buses); q(regulated)]. No CPF or reference
%   limiting answer is used. A nearby single Q/V contact is corrected to a
%   hard CEP; oriented a and the scalar Schur sensitivity beta classify it.
%   An ordinary CEP is recorded, never returned as a limiting point. A hard
%   SNB is reported only after a separate fixed-mode fold correction, hard
%   graph checks, simple-fold/max-loading tests, and a local incident PF.
%
%   Hard modes: 0=voltage regulation, +1=Qmax, -1=Qmin. OPTS.hard_modes
%   supplies previously established modes; otherwise only clear smooth
%   plateaus establish saturated modes. Unresolved simultaneous hard contacts,
%   tangent/reversed events and failed corrections remain UNCLASSIFIED.
%
%   EVENT.type is LIB, SNB or UNCLASSIFIED. Its proof is LOCAL: neither
%   first-event ordering nor connection to the base case is certified here.
%   Those two requirements belong to the caller's tracked branch evidence.
%
%   Optional settings (all may be omitted):
%     cep_tol=1e-10, hard_fold_tol=1e-9, hard_pf_tol=1e-10,
%     hard_max_iter=35, hard_line_search=24, min_rcond=1e-12,
%     a_tol=1e-7, beta_tol=1e-7, mode_q_tol=1e-7, mode_v_tol=1e-7,
%     event_voltage_factor=0.8, event_q_fraction=0.02,
%     classify_lambda_tol=max(.005,20*max(gamma)),
%     classify_state_tol=max(.03,20*max(gamma)).
%   The two matching tolerances are relative to max(1,abs(seed)). They are
%   deliberately explicit; widening them does not establish branch ordering.

if nargin < 5 || isempty(opts), opts = struct(); end
if nargin < 4, w = []; end
m = canonical_model(model);
x = x(:); w = w(:);
event = empty_event(lambda, x);
if numel(x) ~= m.N || ~isreal(x) || any(~isfinite(x)) || ...
        ~isscalar(lambda) || ~isreal(lambda) || ~isfinite(lambda)
    event.message = 'Invalid smooth-candidate state or loading parameter.';
    return;
end
event.V = state_voltage(m,x);
gmax = max([0; m.gamma(:)]);
settings = make_settings(opts,gmax);
if any(x(m.idx.vm) <= 0)
    event.message = 'The smooth candidate has nonpositive voltage magnitudes.';
    return;
end

[modes, modes_ok, why] = infer_modes(m,x,opts,settings);
event.modes = modes;
if ~modes_ok, event.message = why; return; end
contacts = find_contacts(m,x,modes,settings,true);
event.diagnostics.smooth_contacts = contacts;
event.diagnostics.mode_source = 'smooth plateaus';
if isfield(opts,'hard_modes') && ~isempty(opts.hard_modes)
    event.diagnostics.mode_source = 'caller-supplied established hard modes';
end

fold=[];
% Several near-limit generators need not be simultaneous hard contacts.
% Project the smooth solution onto the hard graph at fixed critical Vm.
% The voltage border remains regular at a simple loading maximum. Compare
% network coordinates with the smooth seed, then compare the full state
% with the projected point (Q can redistribute across low-impedance ties).
if numel(contacts)>1 && ~strcmp(event.diagnostics.mode_source,'caller-supplied established hard modes')
    [y,L,md,ok]=project_graph(m,x,lambda,modes,settings);
    if ok
        event.diagnostics.projection=struct('lambda',L,'changed',nnz(md~=modes));
        x=y; lambda=L; modes=md;
        [contacts,modes,fold]=terminal_modes(m,x,lambda,modes,w,settings);
        event.diagnostics.mode_source='bordered hard graph projection';
    end
end

ordinary = [];
if numel(contacts) >= 1
    contacts = rank_contacts(m, x, contacts);
    best_fail_msg = '';
    resolved = false;
    for ic = 1:numel(contacts)
        c = contacts(ic);
        incoming = modes; incoming(c.index) = 0;
        [xc,lc,ok,correction] = correct_cep(m,x,lambda,incoming,c,settings);
        if ~ok
            best_fail_msg = ['Hard CEP correction failed: ',correction.message];
            continue;
        end
        if ~is_near(xc,lc,x,lambda,settings)
            best_fail_msg = 'Corrected CEP does not match the local smooth-fold candidate.';
            continue;
        end
        [feasible,fd] = hard_feasible(m,xc,incoming,settings);
        if ~feasible
            best_fail_msg = 'Other hard controls are infeasible at the corrected CEP.';
            continue;
        end
        all_contacts = find_contacts(m,xc,incoming,settings,false);
        if numel(all_contacts) ~= 1 || all_contacts(1).index ~= c.index || ...
                all_contacts(1).sigma ~= c.sigma
            best_fail_msg = 'The corrected point has multiple or unresolved control exchanges.';
            continue;
        end
        resolved = true;
        event.diagnostics.cep_correction = correction;
        event.diagnostics.mode_feasibility = fd;
        break;
    end
    if ~resolved
        if numel(contacts) > 1
            event.message = ['No verified single CEP among nearby candidates. Last failure: ',best_fail_msg];
        else
            event.message = best_fail_msg;
        end
        return;
    end
    [a,beta,sd] = cep_sensitivities(m,xc,lc,incoming,c,settings);
    event.a = a; event.beta = beta;
    event.bus = m.bus_external(c.bus);
    event.bus_internal = c.bus;
    event.side = c.side; event.sigma = c.sigma;
    event.diagnostics.cep_sensitivities = sd;
    event.diagnostics.cep = struct('x',xc,'lambda',lc,'V',state_voltage(m,xc), ...
        'modes_incoming',incoming,'a',a,'beta',beta,'side',c.side, ...
        'bus',event.bus,'residual',correction.residual);
    if ~sd.regular || c.sigma*a <= settings.a_tol*sd.a_scale || ...
            abs(beta) <= settings.beta_tol*sd.beta_scale
        event.message = 'CEP is tangent/reversed or its eliminated network/sensitivities are unresolved.';
        return;
    end
    [incident,incident_ok] = regular_incident(m,xc,lc,incoming,-1,settings);
    event.diagnostics.cep_incident = incident;
    if ~incident_ok
        event.message = 'The incoming hard-mode branch could not be matched locally to the CEP.';
        return;
    end
    if beta < 0
        event.type = 'LIB'; event.lambda = lc; event.x = xc;
        event.V = state_voltage(m,xc); event.modes = incoming;
        event.verified = true;
        event.message = 'Locally verified single hard LIB: sigma*a>0 and beta<0; event ordering is not certified.';
        return;
    end
    % beta>0: a feasible limited branch exists; this CEP is not a collapse.
    outgoing = incoming; outgoing(c.index) = c.sigma;
    [post,post_ok] = regular_incident(m,xc,lc,outgoing,1,settings);
    event.diagnostics.cep_outgoing = post;
    ordinary = event.diagnostics.cep;
    ordinary.type = 'CEP'; ordinary.modes_outgoing = outgoing;
    event.ordinary_cep = ordinary;
    if ~post_ok
        event.message = 'Ordinary CEP identified, but its outgoing limited branch was not matched numerically.';
        return;
    end
    modes = outgoing;
end

% A saturated device can have exchanged control long before the smooth
% terminal fold. Such a plateau is an established hard mode, not a new CEP.
if isempty(fold)
    [xf,lf,wf,ok,fd] = correct_hard_fold(m,x,lambda,w,modes,settings);
else
    xf=fold.x; lf=fold.lambda; wf=fold.w; ok=true; fd=fold.diagnostics;
end
event.diagnostics.hard_fold = fd;
if ~ok
    event.message = ['No verified local hard SNB: ',fd.message];
    return;
end
match=1:m.N;
if strcmp(event.diagnostics.mode_source,'bordered hard graph projection')
    match=[m.idx.va(:);m.idx.vm(:)];
end
if ~is_near(xf(match),lf,x(match),lambda,settings)
    event.message = 'Corrected hard fold does not match the smooth candidate.';
    return;
end
if ~isempty(ordinary) && lf <= ordinary.lambda + settings.lambda_order_tol
    event.message = 'The corrected hard fold is not beyond the ordinary CEP in the loading direction.';
    return;
end
[feasible,md] = hard_feasible(m,xf,modes,settings);
event.diagnostics.mode_feasibility = md;
if ~feasible
    event.message = 'The fixed-mode fold violates the hard device response graph.';
    return;
end
if ~isempty(find_contacts(m,xf,modes,settings,false))
    event.message = 'Hard fold coincides with a Q/V contact; fold/event interaction needs separate analysis.';
    return;
end
[checks,fold_ok,v] = verify_simple_maximum(m,xf,lf,wf,modes,settings);
event.diagnostics.fold_checks = checks;
if ~fold_ok
    event.message = ['Hard fold regularity/loading-maximum test failed: ',checks.message];
    return;
end
[incident,incident_ok] = fold_incident(m,xf,lf,v,modes,checks.curvature,settings);
event.diagnostics.fold_incident = incident;
if ~incident_ok
    event.message = 'A locally feasible incident hard branch could not be matched to the corrected fold.';
    return;
end
event.type = 'SNB'; event.lambda = lf; event.x = xf;
event.V = state_voltage(m,xf); event.w = wf; event.modes = modes;
% A scalar Q/V sensitivity belongs to a CEP, not to an ordinary hard fold.
% Preserve any earlier exchange in ordinary_cep/diagnostics instead of
% displaying its bus or sensitivities as if they located the terminal SNB.
event.bus=NaN;event.bus_internal=NaN;event.side='';event.sigma=NaN;
event.a=NaN;event.beta=NaN;
event.verified = true;
if isempty(ordinary)
    event.message = 'Locally verified hard fixed-mode loading-maximum SNB; earlier event ordering is not certified.';
else
    event.message = 'Ordinary CEP recorded; a separate outgoing-mode loading-maximum SNB was verified locally.';
end
end

function e = empty_event(lambda,x)
e = struct('type','UNCLASSIFIED','lambda',lambda,'V',[],'x',x,'w',[], ...
    'bus',NaN,'bus_internal',NaN,'side','','sigma',NaN,'a',NaN, ...
    'beta',NaN,'verified',false,'message','','modes',[], ...
    'ordinary_cep',[],'local_only',true,'base_branch_verified',false, ...
    'event_order_verified',false,'diagnostics',struct());
end

function m = canonical_model(m)
if ~isfield(m,'regulated'), m.regulated = m.pv; end
if ~isfield(m,'vm_buses'), m.vm_buses = m.nonref; end
if ~isfield(m,'reg_vm_pos')
    [found,m.reg_vm_pos] = ismember(m.regulated,m.vm_buses);
    assert(all(found),'hard_classification:Model','A regulated voltage is absent from vm_buses.');
end
m.nonref=m.nonref(:); m.vm_buses=m.vm_buses(:);
m.regulated=m.regulated(:); m.reg_vm_pos=m.reg_vm_pos(:);
m.nva=numel(m.nonref); m.nvm=numel(m.vm_buses); m.nc=numel(m.regulated);
assert(m.N==m.nva+m.nvm+m.nc,'hard_classification:Model','Incompatible expanded-state dimension.');
m.Qmin=m.Qmin(:); m.Qmax=m.Qmax(:); m.Vset=m.Vset(:);
if ~isfield(m,'gamma') || isempty(m.gamma),m.gamma=zeros(m.nc,1);end
if isscalar(m.gamma),m.gamma=repmat(m.gamma,m.nc,1);end
m.gamma=m.gamma(:);
m.active=isfinite(m.Qmin)&isfinite(m.Qmax)&(m.Qmax>m.Qmin);
if isfield(m,'control_mask'),m.active=m.active & logical(m.control_mask(:));end
if ~isfield(m,'bus_external')
    if isfield(m,'bus_i2e')
        m.bus_external=m.bus_i2e(:);
    elseif isfield(m,'mpcb')&&isfield(m.mpcb,'order')
        m.bus_external=m.mpcb.order.bus.i2e(:);
    else
        m.bus_external=(1:m.nb)';
    end
end
m.fl_hard=[m.dPload(m.nonref)-m.dPgen(m.nonref); ...
    m.dQload(m.vm_buses)-m.dQgenfixed(m.vm_buses);zeros(m.nc,1)];
end

function s = make_settings(o,gamma)
s=struct('cep_tol',opt(o,'cep_tol',1e-10), ...
    'fold_tol',opt(o,'hard_fold_tol',1e-9),'pf_tol',opt(o,'hard_pf_tol',1e-10), ...
    'max_iter',opt(o,'hard_max_iter',35),'max_ls',opt(o,'hard_line_search',24), ...
    'min_rcond',opt(o,'min_rcond',1e-12),'a_tol',opt(o,'a_tol',1e-7), ...
    'beta_tol',opt(o,'beta_tol',1e-7),'q_tol',opt(o,'mode_q_tol',1e-7), ...
    'v_tol',opt(o,'mode_v_tol',1e-7), ...
    'contact_v_tol',opt(o,'contact_voltage_tol',1e-7), ...
    'contact_q_tol',opt(o,'contact_q_tol',1e-7), ...
    'candidate_v_factor',opt(o,'event_voltage_factor',0.8), ...
    'candidate_q_fraction',opt(o,'event_q_fraction',.02), ...
    'match_lambda',opt(o,'classify_lambda_tol',max(.005,20*gamma)), ...
    'match_state',opt(o,'classify_state_tol',max(.03,20*gamma)), ...
    'min_voltage',opt(o,'hard_min_voltage',.02), ...
    'max_voltage',opt(o,'hard_max_voltage',3), ...
    'min_lambda',opt(o,'hard_min_lambda',0), ...
    'lambda_order_tol',opt(o,'lambda_order_tol',1e-8), ...
    'chi_tol',opt(o,'fold_transversality_tol',1e-8), ...
    'omega_tol',opt(o,'fold_curvature_tol',1e-8), ...
    'null_tol',opt(o,'fold_null_tol',1e-7), ...
    'probe_step',opt(o,'hard_probe_step',1e-5), ...
    'probe_radius',opt(o,'hard_probe_radius',.02));
end

function [modes,ok,why] = infer_modes(m,x,o,s)
modes=zeros(m.nc,1);ok=true;why='';
if isfield(o,'hard_modes') && ~isempty(o.hard_modes)
    modes=o.hard_modes(:);
    if numel(modes)~=m.nc || any(~ismember(modes,[-1 0 1])) || any(modes(~m.active)~=0)
        ok=false;why='Invalid established hard_modes vector.';return;
    end
    return;
end
vm=x(m.idx.vm(m.reg_vm_pos));vm=vm(:);q=x(m.idx.q);q=q(:);
for k=1:m.nc
    if ~m.active(k),continue;end
    qt=max(s.q_tol,s.candidate_q_fraction*(m.Qmax(k)-m.Qmin(k)));
    if vm(k)<m.Vset(k)-m.gamma(k)/2-s.v_tol && abs(q(k)-m.Qmax(k))<=qt
        modes(k)=1;
    elseif vm(k)>m.Vset(k)+m.gamma(k)/2+s.v_tol && abs(q(k)-m.Qmin(k))<=qt
        modes(k)=-1;
    end
end
end

function cs = find_contacts(m,x,modes,s,near_smooth)
cs=struct('index',{},'bus',{},'sigma',{},'side',{},'limit',{});
vm=x(m.idx.vm(m.reg_vm_pos));vm=vm(:);q=x(m.idx.q);q=q(:);
for k=1:m.nc
    if ~m.active(k),continue;end
    if near_smooth
        if modes(k)~=0,continue;end
        vt=max(s.contact_v_tol,s.candidate_v_factor*m.gamma(k));
        qt=max(s.contact_q_tol,s.candidate_q_fraction*(m.Qmax(k)-m.Qmin(k)));
    else
        vt=s.contact_v_tol;qt=s.contact_q_tol;
    end
    if abs(vm(k)-m.Vset(k))>vt,continue;end
    for sg=[1 -1]
        lim=m.Qmax(k);side='upper';
        if sg<0,lim=m.Qmin(k);side='lower';end
        if abs(q(k)-lim)<=qt
            cs(end+1)=struct('index',k,'bus',m.regulated(k), ...
                'sigma',sg,'side',side,'limit',lim); %#ok<AGROW>
        end
    end
end
end

function [f,J,fl,H,V] = hard_eval(m,x,lambda,modes,w)
if nargin<5,w=[];end
V=state_voltage(m,x);S=V.*conj(m.Ybus*V);
P=m.Pgen0+lambda*m.dPgen-m.Pload0-lambda*m.dPload;
Q=m.Qgenfixed0+lambda*m.dQgenfixed-m.Qload0-lambda*m.dQload;
q=x(m.idx.q);q=q(:);
control=x(m.idx.vm(m.reg_vm_pos));control=control(:)-m.Vset;
control(modes==1)=q(modes==1)-m.Qmax(modes==1);
control(modes==-1)=q(modes==-1)-m.Qmin(modes==-1);
f=[real(S(m.nonref))-P(m.nonref); ...
    imag(S(m.vm_buses))-Q(m.vm_buses)-m.Cq*q;control];
fl=m.fl_hard;J=[];H=[];
if nargout>=2
    [Sa,Sm]=dSbus_dV(m.Ybus,V);
    cols=m.idx.vm(m.reg_vm_pos);cols=cols(:);
    cols(modes~=0)=m.idx.q(modes~=0);
    C=sparse((1:m.nc)',cols,ones(m.nc,1),m.nc,m.N);
    J=[real(Sa(m.nonref,m.nonref)),real(Sm(m.nonref,m.vm_buses)),sparse(m.nva,m.nc); ...
       imag(Sa(m.vm_buses,m.nonref)),imag(Sm(m.vm_buses,m.vm_buses)),-m.Cq;C];
end
if ~isempty(w) && nargout>=4
    c=zeros(m.nb,1);
    c(m.nonref)=w(1:m.nva);
    c(m.vm_buses)=c(m.vm_buses)-1i*w(m.nva+(1:m.nvm));
    [Haa,Hav,Hva,Hvv]=d2Sbus_dV2(m.Ybus,V,c);
    Hv=[real(Haa(m.nonref,m.nonref)),real(Hav(m.nonref,m.vm_buses)); ...
        real(Hva(m.vm_buses,m.nonref)),real(Hvv(m.vm_buses,m.vm_buses))];
    H=blkdiag(Hv,sparse(m.nc,m.nc));
end
end

function V = state_voltage(m,x)
V=m.V0;
va=angle(V);vm=abs(V);
va(m.nonref)=x(m.idx.va);vm(m.vm_buses)=x(m.idx.vm);
V=vm.*exp(1i*va);
end

function [x,lambda,ok,d] = correct_cep(m,x,lambda,modes,c,s)
x=project_controls(m,x,modes);x(m.idx.q(c.index))=c.limit;
ok=false;history=[];message='iteration limit';
eq=sparse(1,m.idx.q(c.index),1,1,m.N);
for it=0:s.max_iter
    [f,J,fl]=hard_eval(m,x,lambda,modes);
    g=[f;x(m.idx.q(c.index))-c.limit];rn=norm(g,inf);
    history(end+1,1)=rn; %#ok<AGROW>
    if rn<=s.cep_tol,ok=true;message='converged';break;end
    if it==s.max_iter || any(~isfinite(g)),break;end
    delta=-([J,sparse(fl);eq,0]\g);
    if any(~isfinite(delta)),message='nonfinite CEP step';break;end
    accepted=false;
    for ls=0:s.max_ls
        alpha=2^-ls;xt=x+alpha*delta(1:m.N);lt=lambda+alpha*delta(end);
        if ~valid_state(m,xt,lt,s,true),continue;end
        ft=hard_eval(m,xt,lt,modes);
        gt=[ft;xt(m.idx.q(c.index))-c.limit];
        if all(isfinite(gt)) && norm(gt,inf)<=(1-1e-4*alpha)*rn
            x=xt;lambda=lt;accepted=true;break;
        end
    end
    if ~accepted,message='CEP line search failed';break;end
end
d=struct('residual',history(end),'history',history,'iterations',numel(history)-1,'message',message);
end

function [a,beta,d] = cep_sensitivities(m,x,lambda,modes,c,s)
[~,J,fl]=hard_eval(m,x,lambda,modes);
vcol=m.idx.vm(m.reg_vm_pos(c.index));qcol=m.idx.q(c.index);
qrow=m.nva+m.reg_vm_pos(c.index);crow=m.nva+m.nvm+c.index;
rows=setdiff((1:m.N)',[qrow;crow],'stable');
cols=setdiff((1:m.N)',[vcol;qcol],'stable');
A=J(rows,cols);HV=J(rows,vcol);HL=fl(rows);qy=J(qrow,cols);
d=struct('regular',false,'rcond_est',0,'network_scaled_rcond_est',0, ...
    'a_scale',1,'beta_scale',1, ...
    'eliminated_dimension',numel(rows));a=NaN;beta=NaN;
if isempty(A),ce=1;else,ce=condest(sparse(A));end
if ~isfinite(ce)||ce<=0||1/ce<s.min_rcond,return;end
% cond(A) alone is 1 for any nonzero scalar A, including an effectively
% zero scalar elimination block at a coincident fixed-mode fold. Compare
% its inverse gain with the scale of the full physical Jacobian as well.
if isempty(A),gain=1;else,gain=norm(A,1)/(ce*max(1,norm(J,1)));end
d.rcond_est=1/ce;d.network_scaled_rcond_est=gain;
if gain<s.min_rcond,return;end
sol=A\[HV,sparse(HL)];
if any(~isfinite(nonzeros(sol))),return;end
beta=full(J(qrow,vcol)-qy*sol(:,1));
a=full(fl(qrow)-qy*sol(:,2));
d.a_scale=max([1,abs(fl(qrow)),abs(full(qy*sol(:,2)))]);
d.beta_scale=max([1,abs(full(J(qrow,vcol))),abs(full(qy*sol(:,1)))]);
d.regular=isfinite(a)&&isfinite(beta);
end

function [x,lambda,w,ok,d] = correct_hard_fold(m,x,lambda,w,modes,s)
x=project_controls(m,x,modes);
[~,J]=hard_eval(m,x,lambda,modes);
if numel(w)~=m.N || any(~isfinite(w)) || norm(w)==0,w=ones(m.N,1);end
w=null_seed(J.',w);
[~,k]=max(abs(w));w=w/w(k);ek=sparse(k,1,1,m.N,1);
ok=false;history=[];message='iteration limit';
for it=0:s.max_iter
    [f,J,fl,H]=hard_eval(m,x,lambda,modes,w);
    F=[f;J.'*w;w(k)-1];rn=norm(F,inf);history(end+1,1)=rn; %#ok<AGROW>
    if rn<=s.fold_tol,ok=true;message='converged';break;end
    if it==s.max_iter || any(~isfinite(F)),break;end
    M=[J,sparse(m.N,m.N),sparse(fl);H,J.',sparse(m.N,1); ...
       sparse(1,m.N),ek.',0];
    dz=-(M\F);
    if any(~isfinite(dz)),message='nonfinite augmented Newton step';break;end
    accepted=false;
    for ls=0:s.max_ls
        alpha=2^-ls;xt=x+alpha*dz(1:m.N);
        wt=w+alpha*dz(m.N+(1:m.N));lt=lambda+alpha*dz(end);
        if ~valid_state(m,xt,lt,s,true),continue;end
        [ft,Jt]=hard_eval(m,xt,lt,modes);Ft=[ft;Jt.'*wt;wt(k)-1];
        if all(isfinite(Ft))&&norm(Ft,inf)<=(1-1e-4*alpha)*rn
            x=xt;w=wt;lambda=lt;accepted=true;break;
        end
    end
    if ~accepted,message='hard-fold line search failed';break;end
end
d=struct('residual',history(end),'history',history,'iterations',numel(history)-1, ...
    'normalization_index',k,'message',message);
end

function z = null_seed(A,z)
z=z(:);z=z/max(norm(z,inf),eps);
shift=1e-8*max(1,norm(A,1));B=A+shift*speye(size(A,1));
for j=1:6
    trial=B\z;
    if any(~isfinite(trial))||norm(trial,inf)==0,break;end
    z=trial/norm(trial,inf);
end
end

function [d,ok,v] = verify_simple_maximum(m,x,lambda,w,modes,s)
wn=w/norm(w,2);[f,J,fl,H]=hard_eval(m,x,lambda,modes,wn);
d=struct('message','','rank_n_minus_one',false,'bordered_rcond_est',0, ...
    'left_null_residual',norm(J.'*wn,inf),'right_null_residual',Inf, ...
    'power_control_residual',norm(f,inf),'chi',NaN,'omega',NaN,'curvature',NaN);
ok=false;v=[];
% A nonsingular bordered matrix plus a nonzero null vector certifies a
% one-dimensional numerical kernel without densifying the sparse network.
r=null_seed(J,ones(m.N,1)+.1*sin((1:m.N)'));r=r/norm(r,2);
B=[J,sparse(wn);sparse(r.'),0];ce=condest(sparse(B));
if ~isfinite(ce)||ce<=0||1/ce<s.min_rcond
    d.message='singular/ill-conditioned bordered rank guard';return;
end
sol=B\[zeros(m.N,1);1];v=sol(1:m.N);
if any(~isfinite(v))||norm(v,2)==0,d.message='no finite right-null candidate';return;end
v=v/norm(v,2);js=max(1,norm(J,1));
d.bordered_rcond_est=1/ce;d.right_null_residual=norm(J*v,inf);
if d.left_null_residual>s.null_tol*js || d.right_null_residual>s.null_tol*js
    d.message='left/right null residual too large';return;
end
d.rank_n_minus_one=true;d.chi=wn.'*fl;d.omega=v.'*H*v;
if abs(d.chi)<=s.chi_tol*max(1,norm(fl,2))
    d.message='loading transversality unresolved';return;
end
if abs(d.omega)<=s.omega_tol*max(1,norm(H,1))
    d.message='quadratic fold nondegeneracy unresolved';return;
end
d.curvature=-d.omega/d.chi;
if ~isfinite(d.curvature)||d.curvature>=-s.omega_tol
    d.message='fold is not a verified loading maximum';return;
end
ok=true;d.message='simple local hard loading-maximum fold';
end

function [p,ok] = regular_incident(m,x,lambda,modes,direction,s)
p=struct('verified',false,'lambda',NaN,'x',[],'V',[],'residual',Inf);ok=false;
x=project_controls(m,x,modes);
for j=0:4
    step=s.probe_step*max(1,abs(lambda))*10^-j;lt=lambda+direction*step;
    [~,J,fl]=hard_eval(m,x,lambda,modes);
    tangent=-(J\fl);xt=x+direction*step*tangent;
    [xt,pfok,res]=fixed_pf(m,xt,lt,modes,s);
    [feasible,~]=hard_feasible(m,xt,modes,s);
    if pfok&&feasible
        p=struct('verified',true,'lambda',lt,'x',xt,'V',state_voltage(m,xt),'residual',res);
        ok=true;return;
    end
end
end

function [p,ok] = fold_incident(m,x,lambda,v,modes,curvature,s)
p=struct('verified',false,'lambda',NaN,'x',[],'V',[],'residual',Inf);ok=false;
step=min(s.probe_step*max(1,abs(lambda)),.5*(-curvature)*s.probe_radius^2);
for j=0:4
    delta=step*10^-j;lt=lambda-delta;t=sqrt(2*delta/(-curvature));
    for signv=[1 -1]
        [xt,pfok,res]=fixed_pf(m,x+signv*t*v,lt,modes,s);
        [feasible,~]=hard_feasible(m,xt,modes,s);
        if pfok&&feasible
            p=struct('verified',true,'lambda',lt,'x',xt,'V',state_voltage(m,xt),'residual',res);
            ok=true;return;
        end
    end
end
end

function [x,ok,res] = fixed_pf(m,x,lambda,modes,s)
x=project_controls(m,x,modes);ok=false;res=Inf;
for it=0:s.max_iter
    [f,J]=hard_eval(m,x,lambda,modes);res=norm(f,inf);
    if res<=s.pf_tol,ok=true;return;end
    if it==s.max_iter||any(~isfinite(f)),return;end
    dx=-(J\f);if any(~isfinite(dx)),return;end
    accepted=false;
    for ls=0:s.max_ls
        alpha=2^-ls;xt=x+alpha*dx;
        if ~valid_state(m,xt,lambda,s,false),continue;end
        ft=hard_eval(m,xt,lambda,modes);
        if all(isfinite(ft))&&norm(ft,inf)<=(1-1e-4*alpha)*res
            x=xt;accepted=true;break;
        end
    end
    if ~accepted,return;end
end
end

function x = project_controls(m,x,modes)
vmidx=m.idx.vm(m.reg_vm_pos);vmidx=vmidx(:);
x(vmidx(modes==0))=m.Vset(modes==0);
x(m.idx.q(modes==1))=m.Qmax(modes==1);
x(m.idx.q(modes==-1))=m.Qmin(modes==-1);
end

function [ok,d] = hard_feasible(m,x,modes,s)
vm=x(m.idx.vm(m.reg_vm_pos));vm=vm(:);q=x(m.idx.q);q=q(:);a=m.active;
d=struct('q_bound_violation',max([0;m.Qmin(a)-q(a);q(a)-m.Qmax(a)]), ...
    'upper_voltage_violation',max([0;vm(modes==1)-m.Vset(modes==1)]), ...
    'lower_voltage_violation',max([0;m.Vset(modes==-1)-vm(modes==-1)]), ...
    'pv_voltage_residual',max([0;abs(vm(modes==0)-m.Vset(modes==0))]), ...
    'upper_q_residual',max([0;abs(q(modes==1)-m.Qmax(modes==1))]), ...
    'lower_q_residual',max([0;abs(q(modes==-1)-m.Qmin(modes==-1))]));
ok=all(isfinite(x))&&all(x(m.idx.vm)>0)&& ...
    d.q_bound_violation<=s.q_tol&&d.upper_voltage_violation<=s.v_tol&& ...
    d.lower_voltage_violation<=s.v_tol&&d.pv_voltage_residual<=s.v_tol&& ...
    d.upper_q_residual<=s.q_tol&&d.lower_q_residual<=s.q_tol;
end

function ok = valid_state(m,x,lambda,s,positive_lambda)
vm=x(m.idx.vm);
ok=isfinite(lambda)&&all(isfinite(x))&&all(vm>s.min_voltage)&&all(vm<s.max_voltage);
if positive_lambda,ok=ok&&lambda>=s.min_lambda;end
end

function yes = is_near(x,lambda,x0,lambda0,s)
yes=abs(lambda-lambda0)<=s.match_lambda*max(1,abs(lambda0))&& ...
    max(abs(x-x0)./max(1,abs(x0)))<=s.match_state;
end

function cs = rank_contacts(m,x,cs)
if numel(cs) <= 1, return; end
vm = x(m.idx.vm(m.reg_vm_pos));
q = x(m.idx.q);
score = zeros(numel(cs),1);
for i = 1:numel(cs)
    k = cs(i).index;
    dv = abs(vm(k) - m.Vset(k)) / max(m.gamma(k), 1e-12);
    dq = abs(q(k) - cs(i).limit) / max(m.Qmax(k) - m.Qmin(k), 1e-12);
    score(i) = hypot(dv, dq);
end
[~, ord] = sort(score, 'ascend');
cs = cs(ord);
end

function value = opt(s,name,fallback)
if isfield(s,name)&&~isempty(s.(name)),value=s.(name);else,value=fallback;end
end

function next=update_modes(m,y,modes,s)
q=y(m.idx.q); dv=y(m.idx.vm(m.reg_vm_pos))-m.Vset;
next=modes;
next(m.active & modes==0 & q>m.Qmax+s.q_tol)=1;
next(m.active & modes==0 & q<m.Qmin-s.q_tol)=-1;
next(modes.*dv>s.v_tol)=0;
end
function [y,L,md,ok]=project_graph(m,x,lambda,md,s)
[~,Js]=eval_smooth_pf_model(m,x,lambda);
v=null_seed(Js,ones(m.N,1));
[~,jj]=max(abs(v(m.idx.vm))); col=m.idx.vm(jj);
E=sparse(1,col,1,1,m.N);
y=x; L=lambda; ok=false;
for iter=1:s.max_iter
    [f,J,fl]=hard_eval(m,y,L,md);
    if norm(f,inf)<=s.pf_tol
        net=[m.idx.va(:);m.idx.vm(:)];
        ok=hard_feasible(m,y,md,s) && is_near(y(net),L,x(net),lambda,s);
        return
    end
    dz=-([J sparse(fl); E 0]\[f;y(col)-x(col)]);
    y=y+dz(1:end-1); L=L+dz(end);
    if ~valid_state(m,y,L,s,true),return;end
    md=update_modes(m,y,md,s);
end
end

function [cs,md,fold]=terminal_modes(m,x,L,md,w,s)
cs=struct('index',{},'bus',{},'sigma',{},'side',{},'limit',{});
% A fixed-mode maximum may lie beyond additional ordinary exchanges.
% Pivot offending controls, checking every proposed fold for feasibility.
fold=[];
initial=md;
seen=zeros(m.nc,8);
for it=1:8
    seen(:,it)=md;
    [y,l,wf,ok,fd]=correct_hard_fold(m,x,L,w,md,s);
    if ~ok,break;end
    next=update_modes(m,y,md,s);
    if isequal(next,md)
        fold=struct('x',y,'lambda',l,'w',wf,'diagnostics',fd);
        return
    end
    if any(all(seen(:,1:it)==next,1)),break;end
    md=next;
end
% A cycle leaves an infeasible trial mode. Use the last feasible
% projected state and its own modes for the tangent calculation.
md=initial;
% Search for a single terminal exchange in the direction of increasing
% loading. The scalar sensitivity and incident PF tests still apply.
[~,J,fl]=hard_eval(m,x,L,md);
d=-(J\fl);
q=x(m.idx.q);dq=d(m.idx.q);
dv=d(m.idx.vm(m.reg_vm_pos)); v=x(m.idx.vm(m.reg_vm_pos))-m.Vset;
dist=inf(m.nc,1);sg=md;
up=m.active & md==0 & dq>0;lo=m.active & md==0 & dq<0;
dist(up)=(m.Qmax(up)-q(up))./dq(up);sg(up)=1;
dist(lo)=(m.Qmin(lo)-q(lo))./dq(lo);sg(lo)=-1;
sat=md.*dv>0;dist(sat)=-v(sat)./dv(sat);
[~,ord]=sort(dist);
for j=ord(:)'
    if ~isfinite(dist(j))||dist(j)>s.match_lambda,break;end
    if dist(j)<-s.lambda_order_tol,continue;end
    lim=m.Qmax(j);side='upper';
    if sg(j)<0,lim=m.Qmin(j);side='lower';end
    c=struct('index',j,'bus',m.regulated(j),'sigma',sg(j),'side',side,'limit',lim);
    inc=md;inc(j)=0;
    [y,l,ok]=correct_cep(m,x,L,inc,c,s);
    if ~ok || ~is_near(y,l,x,L,s) || ~hard_feasible(m,y,inc,s),continue;end
    [a,beta]=cep_sensitivities(m,y,l,inc,c,s);
    if sg(j)*a>0 && beta<0,cs=c;return;end
end
end


