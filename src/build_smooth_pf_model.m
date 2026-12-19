function [model, z0] = build_smooth_pf_model(mpcb, mpct, mpopt, opts)
%BUILD_SMOOTH_PF_MODEL Constant-power PF with selected C2 quintic Q/V controls.
%   [MODEL,Z0] = BUILD_SMOOTH_PF_MODEL(BASE,TARGET,MPOPT,OPTS)
%   opts.regulated_buses contains external bus IDs of original nonreference
%   PV buses. An absent field selects all such PV buses; an explicit []
%   selects none and recovers the ordinary fixed-PV/PQ power-flow model.
%   Co-located online generators share a setpoint and are aggregated in Q.
%
%   State: [Va(nonref); Vm(vm_buses); q(regulated)], in radians and p.u.
%   vm_buses=[original PQ; regulated]. Unselected PV and REF voltages stay
%   fixed. Rows: [P(nonref); Q(vm_buses); q-g_gamma(V)].
%   opts.gamma is an absolute full voltage width, scalar or per selected
%   regulator (default 1e-3).
%   opts.initial_voltage is an optional INTERNAL-order complex seed;
%   otherwise run_base_pf=true runs an unlimited-Q base PF for initialization.
%   This constructor does not classify a hard-limit event or trace a branch.

if nargin < 3 || isempty(mpopt)
    mpopt = mpoption('verbose', 0, 'out.all', 0);
end
if nargin < 4 || isempty(opts), opts = struct(); end
define_constants;
base_ext = loadcase(mpcb);
target_ext = loadcase(mpct);
validate_case_pair(base_ext, target_ext);
validate_constant_loads(mpopt);
base = ext2int(base_ext);
target = ext2int(target_ext);
if size(base.bus,1) ~= size(target.bus,1) || ...
        ~isequal(base.order.bus.i2e, target.order.bus.i2e) || ...
        ~isequal(base.gen(:,GEN_BUS), target.gen(:,GEN_BUS))
    error('smooth_pf:InternalOrdering', ...
        'Base and target must have identical active internal ordering.');
end
nb = size(base.bus,1);
[ref, original_pv, pq] = bustypes(base.bus, base.gen);
if numel(ref) ~= 1 || sum(base.bus(:,BUS_TYPE) == REF) ~= 1
    error('smooth_pf:ReferenceBus', 'Exactly one online reference bus is required.');
end
if nb < 2 || numel(original_pv)+numel(pq) ~= nb-1
    error('smooth_pf:BusTypes', 'One REF and ordinary nonreference PV/PQ buses are required.');
end
if any(conncomp(graph(base.branch(:,F_BUS), base.branch(:,T_BUS), [], nb)) ~= 1)
    error('smooth_pf:Island', 'The active network must be connected.');
end
bus_i2e = base.order.bus.i2e(:);
explicit_reg = isfield(opts, 'regulated_buses');
if explicit_reg
    selected = opts.regulated_buses;
    if ~isnumeric(selected) || ~isreal(selected) || ...
            any(~isfinite(selected(:))) || any(selected(:) ~= fix(selected(:)))
        error('smooth_pf:RegulatedBuses', 'regulated_buses must contain distinct external integer bus IDs.');
    end
    selected = selected(:);
    if numel(unique(selected)) ~= numel(selected)
        error('smooth_pf:RegulatedBuses', 'regulated_buses must not contain duplicate IDs.');
    end
    [present, regulated] = ismember(selected, bus_i2e);
    if ~all(present) || ~all(ismember(regulated, original_pv))
        error('smooth_pf:RegulatedBuses', ...
            'Only active original nonreference PV buses can be selected, using external IDs.');
    end
else
    regulated = original_pv(:);
    selected = bus_i2e(regulated);
end
regulated = regulated(:);
on = find(base.gen(:,GEN_STATUS) > 0);
Cg = sparse(base.gen(on,GEN_BUS), (1:numel(on))', 1, nb, numel(on));
Pgen0 = Cg*base.gen(on,PG)/base.baseMVA;
dPgen = Cg*(target.gen(on,PG)-base.gen(on,PG))/base.baseMVA;
Qgen0 = Cg*base.gen(on,QG)/base.baseMVA;
dQgen = Cg*(target.gen(on,QG)-base.gen(on,QG))/base.baseMVA;

% Validate common voltage settings also at fixed PV and reference buses.
voltage_buses = [ref(:); original_pv(:)];
voltage_setpoints = zeros(numel(voltage_buses),1);
for k = 1:numel(voltage_buses)
    rows = on(base.gen(on,GEN_BUS) == voltage_buses(k));
    settings = base.gen(rows,VG);
    if isempty(rows) || any(~isfinite(settings)) || any(settings <= 0) || ...
            max(settings)-min(settings) > 1e-10
        error('smooth_pf:VoltageSetpoints', ...
            'Online generators at external bus %g must share one positive VG.', bus_i2e(voltage_buses(k)));
    end
    voltage_setpoints(k) = settings(1);
end

deg_pv_buses = zeros(0,1);
deg_pv_Q = zeros(0,1);
if ~explicit_reg
    keep_reg = true(numel(regulated), 1);
    for k = 1:numel(regulated)
        rows = on(base.gen(on,GEN_BUS) == regulated(k));
        lo = base.gen(rows,QMIN); hi = base.gen(rows,QMAX);
        if any(hi < lo)
            error('smooth_pf:ReactiveBounds', ...
                'Selected external bus %g requires ordered generator Q limits.', selected(k));
        end
        qlo = sum(lo)/base.baseMVA;
        qhi = sum(hi)/base.baseMVA;
        if ~isfinite(qlo) && ~isfinite(qhi) && qlo < 0 && qhi > 0
            % Unlimited reactive capability: keep as fixed-voltage PV bus.
            keep_reg(k) = false;
        elseif ~isfinite(qlo) || ~isfinite(qhi)
            error('smooth_pf:ReactiveBounds', ...
                'Selected external bus %g requires finite ordered generator Q limits.', selected(k));
        elseif abs(qhi - qlo) <= 1e-9
            % Zero reactive range (Qmax == Qmin): treat as fixed-Q PQ bus.
            keep_reg(k) = false;
            deg_pv_buses(end+1,1) = regulated(k); %#ok<AGROW>
            deg_pv_Q(end+1,1) = 0.5*(qlo + qhi); %#ok<AGROW>
        end
    end
    regulated = regulated(keep_reg);
    selected = bus_i2e(regulated);
end

unregulated_pv = setdiff(original_pv, [regulated; deg_pv_buses], 'stable');
nonref = setdiff((1:nb)', ref, 'stable');
vm_buses = [pq(:); deg_pv_buses(:); regulated];
nva = numel(nonref); nvm = numel(vm_buses); nreg = numel(regulated);
Qmin = zeros(nreg,1); Qmax = zeros(nreg,1); Vset = zeros(nreg,1);
reg_gen_rows = cell(nreg,1); reg_gen_external_rows = cell(nreg,1);
gen_i2e = external_generator_rows(base);
for k = 1:nreg
    rows = on(base.gen(on,GEN_BUS) == regulated(k));
    lo = base.gen(rows,QMIN); hi = base.gen(rows,QMAX);
    if any(~isfinite(lo)) || any(~isfinite(hi)) || any(hi < lo)
        error('smooth_pf:ReactiveBounds', ...
            'Selected external bus %g requires finite ordered generator Q limits.', selected(k));
    end
    Qmin(k) = sum(lo)/base.baseMVA;
    Qmax(k) = sum(hi)/base.baseMVA;
    Vset(k) = base.gen(rows(1),VG);
    reg_gen_rows{k} = rows;
    reg_gen_external_rows{k} = gen_i2e(rows);
end
if any(Qmax <= Qmin)
    error('smooth_pf:ZeroReactiveRange', 'Each selected aggregate must have Qmax>Qmin.');
end
gamma = expand_positive(option(opts,'gamma',1e-3), nreg, 'gamma');
control_scale = ones(nreg,1);
[Ybus,~,~] = makeYbus(base.baseMVA,base.bus,base.branch);
Pload0 = base.bus(:,PD)/base.baseMVA;
Qload0 = base.bus(:,QD)/base.baseMVA;
dPload = (target.bus(:,PD)-base.bus(:,PD))/base.baseMVA;
dQload = (target.bus(:,QD)-base.bus(:,QD))/base.baseMVA;
Qgenfixed0 = Qgen0; dQgenfixed = dQgen;
% One actual aggregate Q replaces all prescribed QG at a regulated bus.
Qgenfixed0(regulated) = 0;
dQgenfixed(regulated) = 0;
if ~isempty(deg_pv_buses)
    Qgenfixed0(deg_pv_buses) = deg_pv_Q;
    dQgenfixed(deg_pv_buses) = 0;
end

init_pf_success = false;
if isfield(opts,'initial_voltage') && ~isempty(opts.initial_voltage)
    V0 = opts.initial_voltage(:);
    init_mode = 'provided_internal_voltage';
elseif option(opts,'run_base_pf',true)
    init_opt = mpoption(mpopt,'pf.enforce_q_lims',0,'verbose',0,'out.all',0);
    [seed,init_pf_success] = runpf(base_ext,init_opt);
    if ~init_pf_success
        error('smooth_pf:BasePowerFlow', ...
            'Unlimited-Q base PF failed; provide a suitable initial_voltage seed.');
    end
    seed = ext2int(seed);
    if ~isequal(seed.order.bus.i2e(:),bus_i2e)
        error('smooth_pf:InitialOrdering','The base PF changed internal bus ordering.');
    end
    V0 = seed.bus(:,VM).*exp(1j*pi/180*seed.bus(:,VA));
    init_mode = 'unlimited_q_base_pf';
else
    V0 = base.bus(:,VM).*exp(1j*pi/180*base.bus(:,VA));
    init_mode = 'case_voltage';
end
if ~isnumeric(V0) || numel(V0) ~= nb || any(~isfinite(V0)) || any(abs(V0) <= 0)
    error('smooth_pf:InitialVoltage', 'initial_voltage must have nb finite nonzero internal-order entries.');
end
% Only fixed voltages are prescribed. Preserve any supplied regulated-bus
% magnitude, so a corrected smooth state can seed a different gamma.
fixed = ismember(voltage_buses,[ref(:);unregulated_pv(:)]);
fixed_buses = voltage_buses(fixed);
V0(fixed_buses) = voltage_setpoints(fixed).*exp(1j*angle(V0(fixed_buses)));
q0full = imag(V0.*conj(Ybus*V0))+Qload0;
q0 = q0full(regulated);
[~,reg_vm_pos] = ismember(regulated,vm_buses);
Cq = sparse(reg_vm_pos,(1:nreg)',ones(nreg,1),nvm,nreg);
idx = struct('va',1:nva,'vm',nva+(1:nvm), ...
    'q',nva+nvm+(1:nreg),'network',1:(nva+nvm));
rows = struct('p',1:nva,'q',nva+(1:nvm), ...
    'control',nva+nvm+(1:nreg),'network',1:(nva+nvm));
z0 = [angle(V0(nonref));abs(V0(vm_buses));q0];
fl = [dPload(nonref)-dPgen(nonref); ...
    dQload(vm_buses)-dQgenfixed(vm_buses);zeros(nreg,1)];
G_support = [dPload(nonref);dQload(vm_buses);zeros(nreg,1)];

model = struct();
model.kind = 'C2-quintic-selected-PV-QV'; model.C2 = true;
model.baseMVA = base.baseMVA; model.nb = nb; model.nr = nva;
model.nva = nva; model.nvm = nvm; model.nreg = nreg;
model.npv = nreg; % compatibility alias: number of modeled regulators
model.nz = nva+nvm; model.N = nva+nvm+nreg; model.nstate = model.N;
model.ref = ref; model.pq = pq; model.original_pv = original_pv;
model.regulated = regulated; model.pv = regulated;
model.unregulated_pv = unregulated_pv; model.nonref = nonref;
model.vm_buses = vm_buses; model.q_buses = vm_buses;
model.reg_vm_pos = reg_vm_pos; model.pvpos = reg_vm_pos;
model.idx = idx; model.rows = rows; model.Cq = Cq;
model.C = [sparse(nreg,nva),Cq.'];
model.Ybus = Ybus;
model.Pgen0 = Pgen0; model.dPgen = dPgen;
model.Pload0 = Pload0; model.dPload = dPload;
model.Qload0 = Qload0; model.dQload = dQload;
model.Qgen0 = Qgen0; model.dQgen = dQgen;
model.Qgenfixed0 = Qgenfixed0; model.dQgenfixed = dQgenfixed;
model.Qmin = Qmin; model.Qmax = Qmax; model.Vset = Vset;
model.gamma = gamma; model.control_scale = control_scale;
model.fl = fl; model.G_support = G_support;
model.support_positive = find(G_support>1e-12);
model.support_zero = find(abs(G_support)<=1e-12);
model.support_negative = find(G_support < -1e-12);
model.V0 = V0; model.q0 = q0; model.z0 = z0; model.x0 = z0;
model.init_pf_success = init_pf_success; model.init_mode = init_mode;
model.initial_q_margin = [q0-Qmin,Qmax-q0];
model.reference_q_limited = false;
model.fixed_voltage_buses = [ref(:);unregulated_pv(:)];
model.fixed_voltage_values = abs(V0(model.fixed_voltage_buses));
model.bus_i2e = bus_i2e; model.regulated_buses_external = selected;
model.ref_external = bus_i2e(ref);
model.nonref_external = bus_i2e(nonref);
model.vm_buses_external = bus_i2e(vm_buses);
model.original_pv_external = bus_i2e(original_pv);
model.reg_gen_rows = reg_gen_rows;
model.reg_gen_external_rows = reg_gen_external_rows;
model.gen_i2e_rows = gen_i2e;
model.row_bus_internal = [nonref;vm_buses;regulated];
model.row_bus_external = bus_i2e(model.row_bus_internal);
model.mpcb = base; model.mpct = target;
model.base_external = base_ext; model.target_external = target_ext;
model.mpopt = mpopt;
model.source = struct('state_units','radians, voltage pu, reactive-power pu', ...
    'selection_units','external bus IDs','reference_q_limited',false, ...
    'topology_fixed',true,'constant_power',true, ...
    'control_law','piecewise quintic; full absolute voltage width gamma');
end

function value = option(opts,field,fallback)
if isfield(opts,field), value=opts.(field); else, value=fallback; end
end

function value = expand_positive(value,n,name)
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || any(value(:)<=0)
    error('smooth_pf:PositiveParameter','%s must be finite and positive.',name);
end
if isscalar(value), value=repmat(value,n,1); else, value=value(:); end
if numel(value)~=n
    error('smooth_pf:ParameterSize','%s must be scalar or one entry per selected regulator.',name);
end
end

function rows = external_generator_rows(mpc)
rows = (1:size(mpc.gen,1))';
if isfield(mpc,'order') && isfield(mpc.order,'gen')
    g = mpc.order.gen;
    if isfield(g,'status') && isfield(g.status,'on') && isfield(g,'i2e')
        rows = g.status.on(g.i2e);
        rows = rows(:);
    end
end
end

function validate_case_pair(a,b)
define_constants;
if ~isscalar(a.baseMVA) || ~isfinite(a.baseMVA) || a.baseMVA<=0 || a.baseMVA~=b.baseMVA
    error('smooth_pf:BaseMVA','Base and target need the same positive baseMVA.');
end
if size(a.bus,1)~=size(b.bus,1) || size(a.gen,1)~=size(b.gen,1) || size(a.branch,1)~=size(b.branch,1)
    error('smooth_pf:CaseSize','Base and target row counts must agree.');
end
assert_same(a.bus(:,[BUS_I BUS_TYPE GS BS BASE_KV]),b.bus(:,[BUS_I BUS_TYPE GS BS BASE_KV]),'bus ordering/types/shunts');
assert_same(a.branch(:,1:13),b.branch(:,1:13),'branch topology/parameters');
assert_same(a.gen(:,[GEN_BUS GEN_STATUS QMIN QMAX VG]),b.gen(:,[GEN_BUS GEN_STATUS QMIN QMAX VG]),'generator status/VG/Q limits');
if (isfield(a,'dcline') && ~isempty(a.dcline)) || (isfield(b,'dcline') && ~isempty(b.dcline))
    error('smooth_pf:UnsupportedDevice','DC-line models are outside this model.');
end
if any(~isfinite(a.bus(:,[PD QD])),'all') || any(~isfinite(b.bus(:,[PD QD])),'all') || ...
        any(~isfinite(a.gen(:,[PG QG])),'all') || any(~isfinite(b.gen(:,[PG QG])),'all')
    error('smooth_pf:NonfiniteLoading','Injections and loading increments must be finite.');
end
end

function assert_same(a,b,name)
same_inf = isinf(a)&isinf(b)&sign(a)==sign(b);
finite = isfinite(a)&isfinite(b);
scale = max(abs([a(finite);b(finite)]),[],'all');
if isempty(scale), scale=1; end
ok = same_inf | (finite & abs(a-b)<=1e-11*max(1,scale));
if ~all(ok(:)), error('smooth_pf:ChangingModel','Base/target must have unchanged %s.',name); end
end

function validate_constant_loads(mpopt)
if isfield(mpopt,'exp') && isfield(mpopt.exp,'sys_wide_zip_loads')
    data=mpopt.exp.sys_wide_zip_loads;
    for key={'pw','qw'}
        if isfield(data,key{1}) && ~isempty(data.(key{1}))
            value=data.(key{1});
            if numel(value)~=3 || ~isreal(value) || any(~isfinite(value(:))) || max(abs(value(:)-[1;0;0]))>1e-12
                error('smooth_pf:VoltageDependentLoad','Only constant-power loads are supported.');
            end
        end
    end
end
end
