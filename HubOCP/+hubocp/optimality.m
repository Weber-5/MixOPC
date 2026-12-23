function k=optimality(nlp,sol)
%OPTIMALITY Re-evaluate discrete KKT residuals in physical coordinates.
% This cross-check uses the NLP's physical callbacks and no Ipopt log values.
% It is distinct from independent continuous-time replay of the dynamics.
L=nlp.layout; x=sol.z; mult=sol.multipliers;
lo=mult.zl;hi=mult.zu;lam=mult.lambda;
assert(isequal(size(x),size(L.lb),size(lo),size(hi)) && ...
    isequal(size(lam),size(nlp.raw.cl)),'hubocp:KKT','Multiplier dimensions do not match the transcription.');
assert(all(isfinite([x;lo;hi;lam])),'hubocp:KKT','Nonfinite primal or multiplier.');
[f,c]=nlp.raw.values(x);
[gradient,J]=nlp.raw.derivatives(x);
stationarity=gradient+J.'*lam-lo+hi;
free=L.lb~=L.ub;
% Ipopt eliminates fixed variables. Their bound multipliers need not be
% unique. Check primal bounds for every variable and stationarity on free ones.
cl=nlp.raw.cl;cu=nlp.raw.cu;
eq=cl==cu;
yl=max(-lam,0);yu=max(lam,0);
yl(eq)=0;yu(eq)=0;
k.objective=abs(f-sol.cost.J)/max(1,abs(f));
k.primal=max([0;L.lb-x;x-L.ub;cl-c;c-cu]);
k.stationarity=norm(stationarity(free),inf);
k.dualFeasibility=max([0;-lo(free);-hi(free);abs(lo(~isfinite(L.lb))); ...
    abs(hi(~isfinite(L.ub)));yl(~isfinite(cl));yu(~isfinite(cu));abs(lam(~nlp.active))]);
products=[weightedGap(x,L.lb,lo,free);weightedGap(x,L.ub,hi,free); ...
    weightedGap(c,cl,yl,~eq);weightedGap(c,cu,yu,~eq)];
k.complementarity=norm(products,inf);
k.sumComplementarity=sum(abs(products));
k.finite=all(isfinite([f;c;gradient;stationarity;products]))&&all(isfinite(nonzeros(J)));
k.maximum=max([k.primal k.stationarity k.dualFeasibility k.complementarity]);
if ~k.finite,k.maximum=inf;end
end

function v=weightedGap(x,bound,y,include)
used=include&isfinite(bound);
v=(x(used)-bound(used)).*y(used);
end
