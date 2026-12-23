function [sol,report]=solve(nlp,warm)
%SOLVE Reusable solve. All user-provided warm starts are in physical coordinates.
env=hubocp.initialize(nlp.opt.ipopt.linear_solver);
o=struct('lb',nlp.lb,'ub',nlp.ub,'cl',nlp.cl,'cu',nlp.cu,'ipopt',nlp.opt.ipopt);
s=nlp.scale;q=nlp.z0; L=nlp.layout;
if nargin<2,warm=nlp.opt.warm;end
mode="cold";
if ~isempty(warm)
    if isnumeric(warm),warm=struct('z',warm);end
    assert(isfield(warm,'z')&&numel(warm.z)==L.nv&&all(isfinite(warm.z(:))),'hubocp:Warm','Invalid primal warm start.');
    q=(warm.z(:)-s.shift)./s.dx;mode="primal";
    if isfield(warm,'multipliers')
        u=warm.multipliers;
        assert(isequal(size(u.zl),size(q))&&isequal(size(u.zu),size(q))&& ...
            isequal(size(u.lambda),size(nlp.active))&&all(isfinite([u.lambda;u.zu;u.zl])) ...
            &&all(u.zu>=0 & u.zl>=0),'hubocp:Warm','Invalid dual warm start.');
        o.zl=u.zl.*s.dx*s.sf; o.zu=u.zu.*s.dx*s.sf;
        o.lambda=u.lambda(nlp.active)*s.sf./s.dc;
        o.ipopt.warm_start_init_point='yes';
        o.ipopt.warm_start_bound_push=1e-8;o.ipopt.warm_start_mult_bound_push=1e-8;
        o.ipopt.warm_start_slack_bound_push=1e-8;
        mode="primal-dual";
    end
end
before=nlp.counts();
[x,info,log,duration]=hubocp.dispatch(q,nlp.funcs,o,env);
times=nlp.times;times.solve=duration;times.total=duration+times.transcribe;
z=x.*s.dx+s.shift;
sol=hubocp.unpack(L,z);
sol.multipliers=struct('zl',info.zl(:)./(s.dx*s.sf),'zu',info.zu(:)./(s.dx*s.sf),'lambda',zeros(nlp.raw.ns,1));
sol.multipliers.lambda(nlp.active)=info.lambda(:).*s.dc/s.sf;
[cost,c]=nlp.raw.values(z);
sol.cost=struct('J',cost);
violation=max([0;L.lb-z;z-L.ub;nlp.raw.cl-c;c-nlp.raw.cu]);
if any(~isfinite([c;cost;z])),violation=inf;end
report=struct('status',info.status,'iterations',info.iter,'cost',cost,'violation',violation, ...
    'times',times,'ipopt',hubocp.statistics(log),'log',log,'start',mode,'calls',nlp.counts()-before, ...
    'success',info.status==0&&violation<=1e-6,'rawVariables',numel(q), ...
    'rawConstraints',nlp.raw.ns,'removedRows',nnz(~nlp.active));
if ~report.success && nlp.opt.recover && all(isfinite(sol.z))
    nlp.opt.recover=false;
    [restored,phase]=hubocp.phaseOne(nlp,sol.z);
    first=report;
    [retry,second]=hubocp.solve(nlp,restored);
    if second.success || second.violation<report.violation
        sol=retry;report=second;
    end
    report.attempts={first,phase,second};
    report.times.solve=first.times.solve+phase.seconds+second.times.solve;
    report.times.total=report.times.transcribe+report.times.solve;
end
end
