function [mesh,stats]=predictMesh(L,k,cfg,locks)
%PREDICTMESH Probe the physical equations on the guess, not an optimized
% solution. No derivatives, NLP iterations, or reference trajectory needed.
% The monitor estimates cell counts by derivative order. Only an aid to
% mesh selection; a subsequent audit is required for acceptance.
a=L.parts{k}; mesh=a.mesh;
stats=struct('probes',0,'predicted',a.K,'used',false);
if cfg.probes==0,mesh=unique([mesh locks]);return;end
N=cfg.probes; z=linspace(0,1,N+1).';base=L.z0(a.times);
t=base(1)+(base(2)-base(1))*z;dt=(base(2)-base(1))/N;
W=reshape(L.z0(a.W),a.d,a.M);
guess=interp1(a.tau(:),W.',z,'linear');
param=repmat(L.z0(a.params).',N+1,1);
[f,g,cost]=hubocp.point(a.model,guess(:,1:a.n),guess(:,a.n+1:end),param,t);
assert(all(isfinite([f g cost]),'all'),'hubocp:Probe','Nonfinite pilot values. Supply a physical startup guess.');
% For Hermite collocation, h*||rate residual|| is fourth order on smooth
% cells, and a quadratic algebraic interpolant has third-order remainder.
F=[f cost];
m=max(order(F,3,dt/(120*cfg.defect),4,N), ...
      order(F,2,dt/(60*cfg.violation),3,N)*double(a.ng>0));
if ~isempty(g),m=max(m,order(g,3,1/(120*cfg.violation),3,N));end
% Near a possible stationary point protect against a box constraint being
% active between adjacent nodes. Use direction changes, not a known root.
limited=isfinite(a.model.states.xl)|isfinite(a.model.states.xu);
if any(limited)
    v=f(:,limited);change=abs(diff(v));
    change(v(1:end-1,:).*v(2:end,:)>0)=0;
    critical=sqrt(max(change,[],2)*dt/(8*cfg.violation));
    m=max(m,movmax(critical,5));
end
m=max(a.K/N,cfg.safety*movmax(m,5));
stats.probes=N+1;stats.predicted=ceil(sum(m));
budget=min(cfg.maxIntervals,max(a.K,stats.predicted));
mesh=hubocp.distribute(z.',m.',budget,locks);
stats.used=true;
end

function y=order(x,d,weight,power,N)
deltas=max(abs(diff(x,d,1)),[],2);
deltas(deltas<64*eps(max(1,max(abs(x),[],'all'))))=0;
edge=floor((d-1)/2);
y=([repmat(deltas(1),edge,1);deltas;repmat(deltas(end),N-numel(deltas)-edge,1)]*weight).^(1/power);
end
