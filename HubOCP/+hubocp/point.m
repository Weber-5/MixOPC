function [f,g,L] = point(p,x,u,par,t)
%POINT Vectorized physical ICLOCS callback. Each row is a node.
data=p.data;
dyn=data.InternalDynamics;
if (isa(x,'casadi.SX')||isa(x,'casadi.MX')) && isfield(data,'symbolicDynamics'),dyn=data.symbolicDynamics;end
if isfield(data,'outputCount'), count=data.outputCount; else, count=nargout(dyn); end
switch count
    case 1, f=dyn(x,u,par,t,data);g=zeros(size(x,1),0);
    case 2, [f,g]=dyn(x,u,par,t,data);
    case 3
        [f,eq,ineq]=dyn(x,u,par,t,data);g=[eq ineq];
    otherwise
        error('hubocp:Dynamics','Set data.outputCount to 1, 2 or 3 for anonymous callbacks.');
end
assert(size(f,2)==numel(p.states.xl)&&size(g,2)==p.constraints.ng_eq+numel(p.constraints.gl), ...
    'hubocp:Dynamics','Dynamics or path constraint dimension mismatch.');
if nargout>2
    L=p.functions_unscaled{1}(x,[],u,[],par,t,data);
    if isscalar(L)&&size(x,1)>1,L=L+0*t;end
    assert(isequal(size(L),[size(x,1) 1]),'hubocp:Cost','One scalar cost per node is required.');
end
end
