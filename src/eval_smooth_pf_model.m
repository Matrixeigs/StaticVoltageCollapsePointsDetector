function [f,J,fl,H,V,q] = eval_smooth_pf_model(model,z,lambda,w,mode)
%EVAL_SMOOTH_PF_MODEL Analytic sparse residual, Jacobian and weighted Hessian.
%   [F,J,FL,H,V,Q]=EVAL_SMOOTH_PF_MODEL(MODEL,Z,LAMBDA,W)
%   H=D_z(J.'*w) for real equations; FL is constant and J_lambda=0.
%   W can be omitted or empty. A single-output call evaluates only F.
%   Optional fifth argument 'hessian_only' skips F/J/FL construction. This
%   explicit mode supports MATLAB, which has no public isargout interface.

if nargin<3 || isempty(lambda), lambda=0; end
if nargin<4, w=[]; end
if nargin<5 || isempty(mode), mode='all'; end
mode=char(mode);
if ~any(strcmpi(mode,{'all','hessian_only'}))
    error('smooth_pf:EvaluationMode','mode must be all or hessian_only.');
end
hessian_only=strcmpi(mode,'hessian_only');
z=z(:);
if ~isnumeric(z) || numel(z)~=model.N || ~isreal(z) || any(~isfinite(z)) || ...
        ~isnumeric(lambda) || ~isscalar(lambda) || ~isreal(lambda) || ~isfinite(lambda)
    error('smooth_pf:State','z must be a finite real model.N vector and lambda a finite real scalar.');
end
if any(z(model.idx.vm)<=0)
    error('smooth_pf:Voltage','Voltage magnitude states must be positive.');
end
need_H=~isempty(w) && nargout>=4;
if hessian_only && ~need_H
    error('smooth_pf:HessianWeights','hessian_only requires w and the fourth output.');
end
if need_H
    w=w(:);
    if ~isnumeric(w) || numel(w)~=model.N || ~isreal(w) || any(~isfinite(w))
        error('smooth_pf:Weights','w must be a finite real model.N vector.');
    end
end
V=model.V0;
angles=angle(V); angles(model.nonref)=z(model.idx.va);
magnitudes=abs(V); magnitudes(model.vm_buses)=z(model.idx.vm);
V=magnitudes.*exp(1j*angles);
q=z(model.idx.q);
[g,gp,gpp]=smooth_q_control(magnitudes(model.regulated),model.Vset, ...
    model.Qmin,model.Qmax,model.gamma);
f=[]; J=[]; fl=[]; H=[];
ia=model.nonref; iv=model.vm_buses;
nva=model.nva; nvm=model.nvm; nc=model.nreg;
if ~hessian_only
    Scalc=V.*conj(model.Ybus*V);
    Pgen=model.Pgen0+lambda*model.dPgen;
    Pload=model.Pload0+lambda*model.dPload;
    Qload=model.Qload0+lambda*model.dQload;
    Qactual=model.Qgenfixed0+lambda*model.dQgenfixed;
    Qactual(model.regulated)=q;
    f=[real(Scalc(ia))-Pgen(ia)+Pload(ia); ...
        imag(Scalc(iv))-Qactual(iv)+Qload(iv); ...
        (q-g)./model.control_scale];
    if nargout>=3, fl=model.fl; end
    if nargout>=2
        [Sa,Sm]=dSbus_dV(model.Ybus,V);
        Dcontrol=spdiags(-gp./model.control_scale,0,nc,nc);
        Qcontrol=spdiags(1./model.control_scale,0,nc,nc);
        J=[real(Sa(ia,ia)),real(Sm(ia,iv)),sparse(nva,nc); ...
            imag(Sa(iv,ia)),imag(Sm(iv,iv)),-model.Cq; ...
            sparse(nc,nva),Dcontrol*model.Cq.',Qcontrol];
    end
end
if need_H
    complex_weights=zeros(model.nb,1);
    complex_weights(ia)=w(model.rows.p);
    complex_weights(iv)=complex_weights(iv)-1j*w(model.rows.q);
    [Haa,Hav,Hva,Hvv]=d2Sbus_dV2(model.Ybus,V,complex_weights);
    network_H=[real(Haa(ia,ia)),real(Hav(ia,iv)); ...
        real(Hva(iv,ia)),real(Hvv(iv,iv))];
    H=blkdiag(network_H,sparse(nc,nc));
    curvature=-w(model.rows.control).*gpp./model.control_scale;
    control_vm=model.idx.vm(model.reg_vm_pos);
    H=H+sparse(control_vm,control_vm,curvature,model.N,model.N);
end
end
