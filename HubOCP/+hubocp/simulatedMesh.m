function [mesh,stats]=simulatedMesh(L,cfg,locks)
%SIMULATEDMESH Size a first grid by integrating a smooth IVP at the guess.
% The supplied input policy must also solve any algebraic equations. The
% pilot is used for local error estimates only. The original NLP still
% includes every algebraic variable, equation, bound and initial guess.
assert(numel(L.parts)==1,'hubocp:Pilot','Use separate phase refinement at mode switches.');
a=L.parts{1};p=a.model;
assert(a.scheme=="hermite" && all(L.lb(a.times)==L.ub(a.times)) && ...
    all(L.lb(a.W(1:a.n,1))==L.ub(a.W(1:a.n,1))), ...
    'hubocp:Pilot','A smooth fixed-clock Hermite phase with known initial state is required.');
assert(all(ismember(locks,a.mesh)),'hubocp:Pilot','Include all locked points in the initial pilot mesh.');
steps=cfg.probes;
if steps==0,steps=max(120,2*a.K);end
assert(steps>=2*a.K,'hubocp:Pilot','Provide at least one pilot step per half interval.');
z=L.z0; tp=z(a.times);duration=tp(2)-tp(1);
t=tp(1)+duration*a.tau; par=z(a.params).';
x=z(a.W(1:a.n,1)).'; nsteps=0;
for j=1:a.M
    if j>1
        span=t(j)-t(j-1); subdivisions=max(1,ceil(span*steps/duration-1e-10));
        dt=span/subdivisions;
        for sub=1:subdivisions
            tj=t(j-1)+(sub-1)*dt;
            f1=rate(x,tj);
            f2=rate(x+(dt/2)*f1,tj+dt/2);
            f3=rate(x+(dt/2)*f2,tj+dt/2);
            f4=rate(x+dt*f3,tj+dt);
            x=x+(dt/6)*(f1+2*f2+2*f3+f4);
        end
        nsteps=nsteps+subdivisions;
    end
    u=cfg.pilotInputs(x,par,t(j),p.data);
    assert(isequal(size(u),[1 a.m])&&all(isfinite([x u])), ...
        'hubocp:Pilot','Invalid predictor input or trajectory. Disable the pilot for stiff or discontinuous dynamics.');
    z(a.W(:,j))=[x u].';
end
% No optimizer objective is available. The pilot cannot certify feasibility.
trial=hubocp.unpack(L,z);trial.cost.J=NaN;
audit=hubocp.audit(L,trial,cfg.samples);
assert(audit.path<=cfg.violation && isfinite(audit.localError) && isfinite(audit.offGrid), ...
    'hubocp:Pilot','Input policy is not consistent with the path equations at the pilot nodes.');
mesh=hubocp.refinementStep(a,audit.phases{1},locks,cfg);
stats=struct('probes',nsteps,'predicted',numel(mesh)-1,'used',true, ...
    'initialIntervals',a.K,'localError',audit.localError,'offGrid',audit.offGrid);
    function f=rate(v,t0)
        y=cfg.pilotInputs(v,par,t0,p.data);
        f=hubocp.point(p,v,y,par,t0);
    end
end
