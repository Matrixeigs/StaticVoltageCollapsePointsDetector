function [base, target, selected, scope] = prepare_pv_q_limits(base, target, opts)
%PREPARE_PV_Q_LIMITS Interpret aggregate Q ranges on the requested PV buses.
% Work on case copies. A fully unbounded Q range retains voltage control.
% A fixed aggregate Q releases the voltage and imposes specified generator Q.
define_constants;
online = find(base.gen(:, GEN_STATUS) > 0);
pv = base.bus(base.bus(:, BUS_TYPE) == PV, BUS_I);
pv = pv(ismember(pv, base.gen(online, GEN_BUS)));
if isfield(opts, 'regulated_buses')
    requested = opts.regulated_buses;
    if ~isnumeric(requested) || ~isreal(requested) || any(~isfinite(requested(:))) || ...
            any(requested(:) ~= fix(requested(:))) || ...
            numel(unique(requested(:))) ~= numel(requested) || ...
            ~all(ismember(requested(:), pv))
        error('smooth_pf:RegulatedBuses', ...
            'regulated_buses must contain distinct external IDs of active nonreference PV buses.');
    end
    pv = requested(:);
end
keep = true(size(pv));
scope = struct('unbounded_buses', zeros(0,1), 'fixed_q_buses', zeros(0,1));
for k = 1:numel(pv)
    bus = pv(k);
    rows = online(base.gen(online, GEN_BUS) == bus);
    lo = base.gen(rows, QMIN);
    hi = base.gen(rows, QMAX);
    if any(isnan(lo) | isnan(hi) | lo > hi | lo == inf | hi == -inf)
        error('smooth_pf:ReactiveBounds', 'Invalid generator Q limits at external bus %g.', bus);
    end
    lower = sum(lo);
    upper = sum(hi);
    if lower == -inf && upper == inf
        keep(k) = false;
        scope.unbounded_buses(end+1,1) = bus;
    elseif lower == upper
        keep(k) = false;
        scope.fixed_q_buses(end+1,1) = bus;
        base.bus(base.bus(:, BUS_I) == bus, BUS_TYPE) = PQ;
        target.bus(target.bus(:, BUS_I) == bus, BUS_TYPE) = PQ;
        base.gen(rows, QG) = lo;
        target.gen(rows, QG) = lo;
    elseif ~isfinite(lower) || ~isfinite(upper)
        error('smooth_pf:OneSidedReactiveBound', ...
            'External bus %g has a one-sided aggregate Q limit; quintic control needs two finite bounds.', bus);
    end
end
selected = pv(keep);
end
